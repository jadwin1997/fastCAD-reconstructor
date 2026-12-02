"""Narrow but genuine analytic reconstruction of capped round cylinders."""

from __future__ import annotations

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

from fastcad.fitting import CylinderFit, fit_cylinder
from fastcad.geometry import GeometryError, Mesh, Segmentation, classify_loops


def capped_cylinder(mesh: Mesh, regions: Segmentation, fit_tolerance: float
                    ) -> tuple[object, CylinderFit]:
    """Reconstruct a single solid bounded by two caps and one full-wrap wall.

    All source facets must be accounted for. A polygonal prism cannot be
    distinguished from tessellation by geometry alone: the caller must
    explicitly opt into a CAD-origin curvature interpretation.
    """
    if len(regions.components) != 1:
        raise GeometryError("ANALYTIC_UNSUPPORTED: expected one connected closed component")
    tri = mesh.triangles
    xyz = mesh.vertices
    raw = np.cross(xyz[tri[:, 1]] - xyz[tri[:, 0]], xyz[tri[:, 2]] - xyz[tri[:, 0]])
    areas = np.linalg.norm(raw, axis=1) / 2
    normals = raw / (2 * areas[:, None])
    support = np.bincount(regions.labels, weights=areas, minlength=len(regions.normals))
    ordered = np.argsort(-support, kind="stable")
    if len(ordered) < 3:
        raise GeometryError("ANALYTIC_UNSUPPORTED: too few distinct surface regions")
    first, second = map(int, ordered[:2])
    cap_a, cap_b = regions.normals[[first, second]]
    if cap_a @ cap_b > -0.999:
        raise GeometryError("ANALYTIC_UNSUPPORTED: no opposing planar caps")
    axis = cap_b.copy()
    height = abs(float(regions.offsets[first] + regions.offsets[second]))
    if height < fit_tolerance:
        raise GeometryError("ANALYTIC_UNSUPPORTED: height under tolerance")
    side_mask = (regions.labels != first) & (regions.labels != second)
    side_ids = np.flatnonzero(side_mask)
    cap_ids = np.flatnonzero(~side_mask)
    if len(side_ids) < 12 or len(cap_ids) < 4:
        raise GeometryError("ANALYTIC_UNSUPPORTED: insufficient curved wall support")
    if np.max(np.abs(normals[side_ids] @ axis)) > 0.1:
        raise GeometryError("ANALYTIC_UNSUPPORTED: walls are not axial rulings")
    side_vertices = np.unique(tri[side_ids])
    fit = fit_cylinder(xyz[side_vertices], normals[side_ids], areas[side_ids],
                       fit_tolerance, minimum_coverage_degrees=300)
    fitted_axis = np.asarray(fit.axis)
    if abs(fitted_axis @ axis) < 0.99999:
        raise GeometryError("ANALYTIC_UNSUPPORTED: wall and cap axes disagree")
    # The fitted axis point is gauged at its sample centroid. Shift it to the
    # minimum cap position to construct a physical finite cylinder.
    start = np.asarray(fit.center) + axis * float(np.min((xyz[tri[cap_ids].ravel()] -
                                                           fit.center) @ axis))
    heights = (xyz - start) @ axis
    if abs(float(np.max(heights)) - height) > fit_tolerance or abs(float(np.min(heights))) > fit_tolerance:
        raise GeometryError("ANALYTIC_UNSUPPORTED: cap elevations disagree")
    for region_id in (first, second):
        cap_rim = np.intersect1d(np.unique(tri[regions.labels == region_id]), side_vertices)
        if len(cap_rim) < 6:
            raise GeometryError("ANALYTIC_UNSUPPORTED: insufficient rim samples")
        cap_points = xyz[cap_rim]
        radial = cap_points - start
        radial -= np.outer(radial @ axis, axis)
        distances = np.linalg.norm(radial, axis=1)
        if np.max(np.abs(distances - fit.radius_mm)) > fit_tolerance:
            raise GeometryError("ANALYTIC_UNSUPPORTED: cap does not have a circular rim")
    shape = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*map(float, start)),
                                            gp_Dir(*map(float, axis))),
                                       float(fit.radius_mm), height).Shape()
    if not BRepCheck_Analyzer(shape).IsValid():
        raise GeometryError("ANALYTIC_INVALID: reconstructed cylinder is not a valid B-rep")
    return shape, fit


def through_bore_prism(mesh: Mesh, regions: Segmentation, fit_tolerance: float
                       ) -> tuple[object, CylinderFit]:
    """Prismatic outer contour with one complete, axial, circular through-bore.

    The CAD-origin assumption is external to this function. The caller must
    validate *all* input geometry against the resulting B-rep before export.
    """
    if len(regions.components) != 1:
        raise GeometryError("ANALYTIC_UNSUPPORTED: bore requires one closed body")
    xyz, triangles = mesh.vertices, mesh.triangles
    raw = np.cross(xyz[triangles[:, 1]] - xyz[triangles[:, 0]],
                   xyz[triangles[:, 2]] - xyz[triangles[:, 0]])
    areas = np.linalg.norm(raw, axis=1) / 2
    normals = raw / (2 * areas[:, None])
    support = np.bincount(regions.labels, weights=areas, minlength=len(regions.normals))
    caps = np.argsort(-support, kind="stable")[:2]
    if len(caps) != 2:
        raise GeometryError("ANALYTIC_UNSUPPORTED: missing opposite cap faces")
    first, second = map(int, caps)
    if regions.normals[first] @ regions.normals[second] > -0.99999:
        raise GeometryError("ANALYTIC_UNSUPPORTED: caps are not parallel and opposed")
    a = classify_loops(xyz, regions.loops[first], regions.normals[first])
    b = classify_loops(xyz, regions.loops[second], regions.normals[second])
    if len(a) != 1 or len(b) != 1 or len(a[0][1]) != 1 or len(b[0][1]) != 1:
        raise GeometryError("ANALYTIC_UNSUPPORTED: requires one through-hole in each cap")
    axis = -regions.normals[first]
    height = float(np.mean((xyz[b[0][0]] - xyz[a[0][0][0]]) @ axis))
    if height <= fit_tolerance:
        raise GeometryError("ANALYTIC_UNSUPPORTED: cap order or separation invalid")
    ring_a: np.ndarray = np.asarray(a[0][1][0], dtype=int)
    ring_b: np.ndarray = np.asarray(b[0][1][0], dtype=int)
    rim = np.unique(np.r_[ring_a, ring_b])
    if len(rim) < 16:
        raise GeometryError("FIT_UNDERCONSTRAINED: bore has too few rim samples")
    side_mask = (regions.labels != first) & (regions.labels != second)
    side_indices = np.flatnonzero(side_mask & np.any(np.isin(triangles, rim), axis=1))
    if len(side_indices) < 16 or np.max(np.abs(normals[side_indices] @ axis)) > 0.1:
        raise GeometryError("ANALYTIC_UNSUPPORTED: bore wall is not axial")
    fit = fit_cylinder(xyz[np.unique(triangles[side_indices])], normals[side_indices],
                       areas[side_indices], fit_tolerance, minimum_coverage_degrees=300)
    if abs(np.asarray(fit.axis) @ axis) < 0.99999:
        raise GeometryError("ANALYTIC_UNSUPPORTED: bore and cap axes disagree")
    center = np.asarray(fit.center)
    base_point = center + axis * float((xyz[ring_a[0]] - center) @ axis)
    for ring, end in ((ring_a, 0), (ring_b, height)):
        delta = xyz[ring] - (base_point + end * axis)
        radial = delta - np.outer(delta @ axis, axis)
        if (np.max(np.abs(np.linalg.norm(radial, axis=1) - fit.radius_mm)) > fit_tolerance or
                np.max(np.abs(delta @ axis)) > fit_tolerance):
            raise GeometryError("ANALYTIC_UNSUPPORTED: bore rim does not match cylinder")
    outline = BRepBuilderAPI_MakePolygon()
    for vertex in a[0][0]:
        outline.Add(gp_Pnt(*map(float, xyz[vertex])))
    outline.Close()
    if not outline.IsDone():
        raise GeometryError("ANALYTIC_UNSUPPORTED: exterior profile is invalid")
    face = BRepBuilderAPI_MakeFace(outline.Wire(), True)
    if not face.IsDone():
        raise GeometryError("ANALYTIC_UNSUPPORTED: exterior face is invalid")
    prism = BRepPrimAPI_MakePrism(face.Face(), gp_Vec(*map(float, axis * height))).Shape()
    margin = max(fit_tolerance, 1e-5)
    tool = BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(*map(float, base_point - margin * axis)),
               gp_Dir(*map(float, axis))), fit.radius_mm, height + 2 * margin).Shape()
    subtraction = BRepAlgoAPI_Cut(prism, tool)
    subtraction.Build()
    if not subtraction.IsDone() or not BRepCheck_Analyzer(subtraction.Shape()).IsValid():
        raise GeometryError("ANALYTIC_INVALID: bore cut could not form a valid solid")
    return subtraction.Shape(), fit


def analytic_solid(mesh: Mesh, regions: Segmentation, fit_tolerance: float
                   ) -> tuple[object, CylinderFit, str]:
    attempts = []
    for label, method in (("right_circular_cylinder", capped_cylinder),
                          ("prismatic_through_bore", through_bore_prism)):
        try:
            shape, fit = method(mesh, regions, fit_tolerance)
            return shape, fit, label
        except GeometryError as exc:
            attempts.append(str(exc))
    raise GeometryError("ANALYTIC_UNSUPPORTED: " + " | ".join(attempts))
