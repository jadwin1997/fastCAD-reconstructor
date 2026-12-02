"""Fast *faceted* organic STEP baseline; not smooth/primitive reconstruction.

Requires the optional GUI dependencies for VTK. The reported proximity checks
mesh vertices against the opposing triangular surface, not a certified bound
over all points of either continuous surface.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any

import numpy as np
import trimesh

from fastcad.geometry import GeometryError
from fastcad.kernel import export_step
from fastcad.printcheck import compare_layers


def _topology(poly: Any) -> tuple[int, float]:
    faces = np.asarray(poly.faces).reshape(-1, 4)[:, 1:]
    mesh = trimesh.Trimesh(vertices=np.asarray(poly.points), faces=faces, process=False)
    if not mesh.is_watertight or not mesh.is_winding_consistent or mesh.volume <= 0:
        raise GeometryError("ORGANIC_TOPOLOGY: mesh must be closed, consistently wound, positive volume")
    # A single connected, closed, orientable surface has even Euler number.
    # Edge incidence alone misses pinched vertices such as those in some scans.
    if mesh.euler_number % 2:
        raise GeometryError("ORGANIC_NONMANIFOLD_VERTEX: odd Euler number; inspect vertex links")
    return int(mesh.euler_number), float(mesh.volume)


def _load_source(input_path: Path, units: str) -> Any:
    scale = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "in": 25.4}.get(units)
    if scale is None:
        raise GeometryError("INPUT_UNITS_REQUIRED: choose mm, cm, m or in")
    try:
        import pyvista as pv
    except ImportError as exc:
        raise GeometryError("ORGANIC_DEPENDENCY: install with uv sync --extra gui") from exc
    try:
        source = pv.read(input_path)
    except Exception as exc:
        raise GeometryError(f"STL_READ_FAILED: {exc}") from exc
    if not isinstance(source, pv.PolyData) or source.n_cells == 0 or not source.is_all_triangles:
        raise GeometryError("ORGANIC_INPUT: expected nonempty triangular STL")
    source.points = np.asarray(source.points, dtype=np.float64) * scale
    if not np.isfinite(source.points).all():
        raise GeometryError("NONFINITE_VERTEX: invalid STL coordinates")
    return source


def _preserving_candidate(source: Any, budget: int) -> Any:
    """MeshLab constrained quadric collapse; never claim that the target is guaranteed."""
    try:
        import pymeshlab as ml
        import pyvista as pv
    except ImportError as exc:
        raise GeometryError("TOPOLOGY_BACKEND_UNAVAILABLE: uv sync --extra gui --extra topology; "
                            "on Linux, install libopengl0 if MeshLab cannot load") from exc
    meshset = ml.MeshSet()
    if not hasattr(meshset, "meshing_decimation_quadric_edge_collapse"):
        raise GeometryError("TOPOLOGY_BACKEND_UNAVAILABLE: MeshLab filter could not load; "
                            "on Linux, install libopengl0")
    meshset.add_mesh(ml.Mesh(vertex_matrix=np.asarray(source.points, dtype=np.float64),
                             face_matrix=np.asarray(source.faces).reshape(-1, 4)[:, 1:].astype(np.int32)))
    try:
        meshset.meshing_decimation_quadric_edge_collapse(
            targetfacenum=budget, preservetopology=True, preserveboundary=True,
            preservenormal=True, autoclean=True)
    except Exception as exc:
        raise GeometryError(f"TOPOLOGY_REDUCTION_FAILED: {exc}") from exc
    mesh = meshset.current_mesh()
    faces = np.asarray(mesh.face_matrix())
    return pv.PolyData(np.asarray(mesh.vertex_matrix()),
                       np.column_stack((np.full(len(faces), 3), faces)).ravel())


def _candidate(source: Any, budget: int, initial_euler: int,
               strategy: str = "auto") -> tuple[Any, dict[str, object]]:
    """Try the fast path first, then a constrained path if its topology changes."""
    if strategy not in ("auto", "fast", "preserve") or budget < 1:
        raise GeometryError("ORGANIC_OPTIONS: strategy must be auto, fast or preserve; faces > 0")
    if source.n_cells <= budget:
        return source, {"method": "unchanged_source", "faces": int(source.n_cells),
                        "status": "topology_preserved"}
    if strategy != "preserve":
        fast = source.decimate(1 - budget / source.n_cells, volume_preservation=True)
        try:
            euler, _ = _topology(fast)
            if euler == initial_euler:
                return fast, {"method": "vtk_quadric", "faces": int(fast.n_cells),
                              "status": "topology_preserved"}
        except GeometryError:
            pass
        if strategy == "fast":
            return fast, {"method": "vtk_quadric", "faces": int(fast.n_cells),
                          "status": "topology_changed"}
    try:
        preserved = _preserving_candidate(source, budget)
        euler, _ = _topology(preserved)
        status = ("topology_changed" if euler != initial_euler else
                  "budget_unmet" if preserved.n_cells > budget else "topology_preserved")
        return preserved, {"method": "meshlab_topology_preserving",
                           "faces": int(preserved.n_cells), "status": status}
    except GeometryError as exc:
        if strategy == "preserve":
            raise
        return fast, {"method": "vtk_quadric", "faces": int(fast.n_cells),
                      "status": "topology_changed", "fallback_error": str(exc)}


def _vertex_distance(source: Any, candidate: Any) -> float:
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    measure = vtk.vtkDistancePolyDataFilter()
    measure.SetInputData(0, source)
    measure.SetInputData(1, candidate)
    measure.SignedDistanceOff()
    measure.ComputeSecondDistanceOn()
    measure.Update()
    maxima = []
    for side in (0, 1):
        distances = measure.GetOutput(side).GetPointData().GetArray("Distance")
        if distances is None:
            raise GeometryError("ORGANIC_DISTANCE_FAILED: no vertex distances returned")
        maxima.append(float(np.max(vtk_to_numpy(distances))))
    return max(maxima)


def _solid_from_facets(candidate: Any) -> object:
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeFace,
        BRepBuilderAPI_MakePolygon,
        BRepBuilderAPI_MakeSolid,
        BRepBuilderAPI_Sewing,
    )
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_SHELL
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    vertices = np.asarray(candidate.points)
    triangles = np.asarray(candidate.faces).reshape(-1, 4)[:, 1:]
    sewing = BRepBuilderAPI_Sewing(1e-6, True, True, True, False)
    for triangle in triangles:
        polygon = BRepBuilderAPI_MakePolygon()
        for index in triangle:
            polygon.Add(gp_Pnt(*map(float, vertices[index])))
        polygon.Close()
        face = BRepBuilderAPI_MakeFace(polygon.Wire(), True)
        if not face.IsDone():
            raise GeometryError("ORGANIC_FACE_FAILED: invalid triangle face")
        sewing.Add(face.Face())
    sewing.Perform()
    shells = TopExp_Explorer(sewing.SewedShape(), TopAbs_SHELL)
    if not shells.More():
        raise GeometryError("ORGANIC_SEW_FAILED: no shell")
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shells.Current())).Solid()
    shells.Next()
    if shells.More() or not BRepCheck_Analyzer(solid).IsValid():
        raise GeometryError("ORGANIC_SEW_FAILED: expected one valid closed STEP solid")
    return solid


def _whole_sphere(source: Any, tolerance_mm: float, euler: int) -> tuple[object, Any] | None:
    """Only promote an entire near-spherical component, never a local skull patch."""
    if euler != 2:
        return None
    size = np.ptp(np.asarray(source.points), axis=0)
    if min(size) <= 0 or max(size) / min(size) > 1.1:
        return None
    points = np.asarray(source.points)
    sample = points[::max(1, len(points) // 50_000)]
    matrix = np.column_stack((2 * sample, np.ones(len(sample))))
    solution = np.linalg.lstsq(matrix, np.sum(sample**2, axis=1), rcond=None)[0]
    center = solution[:3]
    radius = float(np.sqrt(solution[3] + center @ center))
    triangles = np.asarray(source.faces).reshape(-1, 4)[:, 1:]
    centroids = points[triangles].mean(axis=1)
    if (not np.isfinite(radius) or radius <= 0 or
        np.max(np.abs(np.linalg.norm(points - center, axis=1) - radius)) >
            min(tolerance_mm / 2, radius * 0.01) or
        np.max(np.abs(np.linalg.norm(centroids - center, axis=1) - radius)) >
            min(tolerance_mm / 2, radius * 0.01)):
        return None
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere
    from OCP.gp import gp_Pnt

    from fastcad.validation import tessellate

    shape = BRepPrimAPI_MakeSphere(gp_Pnt(*map(float, center)), radius).Shape()
    triangles = tessellate(shape, max(0.005, tolerance_mm / 10))
    import pyvista as pv

    faces = np.column_stack((np.full(len(triangles.faces), 3), triangles.faces)).ravel()
    candidate = pv.PolyData(np.asarray(triangles.vertices), faces)
    return shape, candidate


def convert_faceted(input_path: Path, units: str, tolerance_mm: float, output: Path,
                    max_faces: int = 6000, layer_height_mm: float | None = None,
                    xy_tolerance_mm: float | None = None, print_axis: str = "z",
                    primitives: bool = False, min_print_island_mm: float = 0.0,
                    strategy: str = "auto"
                    ) -> dict[str, object]:
    """Choose a face budget by measured vertex error; reject if none meets it.

    This is a deliberately honest fast baseline, **not** a primitive fitter.
    The minimum 1500 faces avoids pretending that a tiny model preserves detail.
    """
    if not np.isfinite(tolerance_mm) or tolerance_mm <= 0 or max_faces < 1500:
        raise GeometryError("ORGANIC_OPTIONS: positive tolerance and >=1500 max faces required")
    if layer_height_mm is None and (xy_tolerance_mm is not None or min_print_island_mm != 0):
        raise GeometryError("PRINT_SETTINGS_INVALID: XY tolerance/island cutoff requires layer height")
    if layer_height_mm is not None and (not np.isfinite(layer_height_mm) or layer_height_mm <= 0 or
                                        xy_tolerance_mm is not None and
                                        (not np.isfinite(xy_tolerance_mm) or xy_tolerance_mm <= 0) or
                                        print_axis not in ("x", "y", "z") or
                                        not np.isfinite(min_print_island_mm) or
                                        min_print_island_mm < 0):
        raise GeometryError("PRINT_SETTINGS_INVALID: positive layer height/XY tolerance and x/y/z axis")
    start = time.perf_counter()
    source = _load_source(input_path, units)
    initial_euler, initial_volume = _topology(source)
    xy_limit = tolerance_mm if xy_tolerance_mm is None else xy_tolerance_mm
    primitive_attempt = _whole_sphere(source, tolerance_mm, initial_euler) if primitives else None
    if primitive_attempt is not None:
        sphere, sphere_mesh = primitive_attempt
        sphere_error = _vertex_distance(source, sphere_mesh)
        if sphere_error <= tolerance_mm:
            sphere_print = (compare_layers(source, sphere_mesh, layer_height_mm, xy_limit,
                                           print_axis, min_island_mm=min_print_island_mm)
                            if layer_height_mm is not None else None)
            if sphere_print is None or (sphere_print["missing_section_layers"] == 0 and
                                        float(sphere_print["observed_max_outline_error_mm"]) <=
                                        xy_limit):
                step = export_step(sphere, output)
                return {"status": "success", "method": "whole_analytical_sphere",
                        "output_level": "analytical_boundary", "primitives_used": ["sphere"],
                         "input_triangles": int(source.n_cells), "output": str(output),
                         "requested_faces": max_faces,
                        "units": "mm", "input_units": units,
                        "target_vertex_surface_error_mm": tolerance_mm,
                        "observed_vertex_surface_error_mm": sphere_error,
                        "error_is_certified_surface_maximum": False, "source_euler": initial_euler,
                        "source_volume_mm3": initial_volume,
                        "volume_deviation_mm3": abs(float(step["volume_mm3"]) - initial_volume),
                        "print_validation": sphere_print,
                        "elapsed_s": time.perf_counter() - start, **step}
    if source.n_cells <= max_faces:
        budgets = [source.n_cells]
    else:
        budgets = []
        budget = min(1500, max_faces)
        while budget < max_faces:
            budgets.append(budget)
            budget = min(budget * 2, max_faces)
        budgets.append(max_faces)
    candidate = None
    measured = float("inf")
    attempts = []
    chosen_print = None
    method = "unchanged_source"
    for budget in budgets:
        reduced, summary = _candidate(source, budget, initial_euler, strategy)
        if summary["status"] != "topology_preserved":
            attempts.append(summary)
            continue
        _, volume = _topology(reduced)
        error = _vertex_distance(source, reduced)
        attempt: dict[str, object] = {**summary, "vertex_surface_error_mm": error,
                                      "volume_difference_fraction": abs(volume - initial_volume) / initial_volume}
        if error <= tolerance_mm and layer_height_mm is not None:
            print_result = compare_layers(source, reduced, layer_height_mm, xy_limit,
                                          print_axis, min_island_mm=min_print_island_mm)
            attempt["print_validation"] = print_result
            if (print_result["missing_section_layers"] == 0 and
                    float(print_result["observed_max_outline_error_mm"]) <= xy_limit):
                chosen_print = print_result
            else:
                attempts.append(attempt)
                continue
        attempts.append(attempt)
        if error <= tolerance_mm:
            candidate, measured = reduced, error
            method = str(summary["method"])
            break
    if candidate is None:
        raise GeometryError(f"ORGANIC_TOLERANCE_UNMET: no topology-preserving candidate "
                            f"within {tolerance_mm:g} mm at <= {max_faces} faces; "
                            f"attempts={attempts}")
    shape = _solid_from_facets(candidate)
    step = export_step(shape, output)
    return {"status": "success", "method": method,
            "output_level": "faceted_boundary", "primitives_used": [],
            "input_triangles": int(source.n_cells),
            "requested_faces": max_faces,
            "output": str(output), "units": "mm", "input_units": units,
            "target_vertex_surface_error_mm": tolerance_mm,
            "observed_vertex_surface_error_mm": measured,
            "error_is_certified_surface_maximum": False, "source_euler": initial_euler,
            "source_volume_mm3": initial_volume,
            "volume_deviation_mm3": abs(float(step["volume_mm3"]) - initial_volume),
            "print_validation": chosen_print, "attempts": attempts,
            "elapsed_s": time.perf_counter() - start, **step}


def preflight(input_path: Path, units: str, budget: int, tolerance_mm: float,
              strategy: str = "auto", preview: Path | None = None) -> dict[str, object]:
    """Check a selected face budget without building/exporting a STEP solid."""
    if not np.isfinite(tolerance_mm) or tolerance_mm <= 0 or budget < 1:
        raise GeometryError("ORGANIC_OPTIONS: positive tolerance and face budget required")
    start = time.perf_counter()
    source = _load_source(input_path, units)
    euler, volume = _topology(source)
    candidate, result = _candidate(source, budget, euler, strategy)
    report: dict[str, object] = {"status": "success", "output_level": "mesh_preflight",
                                 "input_triangles": int(source.n_cells), "source_euler": euler,
                                 "source_volume_mm3": volume, "requested_faces": budget,
                                 "max_deviation_mm": tolerance_mm, "units": "mm",
                                 "input_units": units, "candidate_topology": result["status"],
                                 **{key: value for key, value in result.items() if key != "status"}}
    if preview is not None:
        preview.parent.mkdir(parents=True, exist_ok=True)
        candidate.save(preview)
        report["preview"] = str(preview)
    if result["status"] in ("topology_preserved", "budget_unmet"):
        _, reduced_volume = _topology(candidate)
        error = _vertex_distance(source, candidate)
        report["observed_vertex_surface_error_mm"] = error
        report["volume_difference_fraction"] = abs(reduced_volume - volume) / volume
        report["candidate_status"] = ("budget_unmet" if result["status"] == "budget_unmet" else
                                      "eligible_for_step" if error <= tolerance_mm else
                                      "deviation_exceeded")
    else:
        report["candidate_status"] = "topology_changed"
    report["elapsed_s"] = time.perf_counter() - start
    return report
