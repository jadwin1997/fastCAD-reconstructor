"""Sampled print-layer contour comparison, not a slicer or printability guarantee."""

from __future__ import annotations

from typing import Any, TypedDict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from fastcad.geometry import GeometryError


class PrintComparison(TypedDict):
    axis: str
    layer_height_mm: float
    xy_tolerance_mm: float
    ignored_islands_under_mm: float
    sampled_layers: int
    total_layers: int
    compared_layers: int
    missing_section_layers: int
    observed_max_outline_error_mm: float
    certified_print_equivalence: bool


def _section_points(mesh: Any, axis: int, height: float, spacing: float,
                    min_island_mm: float) -> np.ndarray:
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    plane = vtk.vtkPlane()
    normal = np.eye(3)[axis]
    plane.SetNormal(*map(float, normal))
    origin = np.zeros(3)
    origin[axis] = height
    plane.SetOrigin(*map(float, origin))
    cutter = vtk.vtkCutter()
    cutter.SetCutFunction(plane)
    cutter.SetInputData(mesh)
    cutter.Update()
    result = cutter.GetOutput()
    if result.GetNumberOfLines() == 0:
        return np.empty((0, 2))
    lines = result.GetLines()
    offsets = vtk_to_numpy(lines.GetOffsetsArray())
    if not np.all(np.diff(offsets) == 2):
        raise GeometryError("PRINT_SECTION_UNSUPPORTED: expected line segments")
    vertices = vtk_to_numpy(result.GetPoints().GetData())[:, [i for i in range(3) if i != axis]]
    edges = vtk_to_numpy(lines.GetConnectivityArray()).reshape(-1, 2)
    graph = coo_matrix((np.ones(2 * len(edges), dtype=np.int8),
                        (np.r_[edges[:, 0], edges[:, 1]],
                         np.r_[edges[:, 1], edges[:, 0]])),
                       shape=(len(vertices), len(vertices))).tocsr()
    groups, labels = connected_components(graph, directed=False)
    keep = np.ones(groups, dtype=bool)
    for group in range(groups):
        subset = vertices[labels == group]
        if len(subset) and max(np.ptp(subset, axis=0)) < min_island_mm:
            keep[group] = False
    edges = edges[keep[labels[edges[:, 0]]]]
    if len(edges) == 0:
        return np.empty((0, 2))
    a, b = vertices[edges[:, 0]], vertices[edges[:, 1]]
    counts = np.maximum(1, np.ceil(np.linalg.norm(b - a, axis=1) / spacing).astype(int))
    # Cap unusual pathological sections rather than allocating an unbounded array.
    if int(counts.sum()) > 300_000:
        raise GeometryError("PRINT_SECTION_TOO_DENSE: lower detail or increase XY tolerance")
    starts = np.repeat(a, counts, axis=0)
    delta = np.repeat(b - a, counts, axis=0)
    positions = np.arange(int(counts.sum())) - np.repeat(np.cumsum(counts) - counts, counts)
    fractions = (positions / np.repeat(counts, counts))[:, None]
    return starts + fractions * delta


def compare_layers(source: Any, candidate: Any, layer_height_mm: float,
                   xy_tolerance_mm: float, axis: str = "z", max_layers: int = 64,
                   min_island_mm: float = 0.0
                   ) -> PrintComparison:
    """Approximate 2D symmetric contour distance at sampled layer midplanes.

    Compares geometric sections, not a real slicer's walls, toolpaths or extrusion.
    Sparse layer sampling and spacing mean this is NOT a certified max error.
    """
    if (not np.isfinite(layer_height_mm) or layer_height_mm <= 0 or
        not np.isfinite(xy_tolerance_mm) or xy_tolerance_mm <= 0 or
        axis not in ("x", "y", "z") or max_layers < 1 or
        not np.isfinite(min_island_mm) or min_island_mm < 0):
        raise GeometryError("PRINT_SETTINGS_INVALID: positive layer height/XY tolerance and x/y/z axis")
    dimension = "xyz".index(axis)
    bounds_a = np.asarray(source.bounds).reshape(3, 2)
    bounds_b = np.asarray(candidate.bounds).reshape(3, 2)
    low = min(float(bounds_a[dimension, 0]), float(bounds_b[dimension, 0]))
    high = max(float(bounds_a[dimension, 1]), float(bounds_b[dimension, 1]))
    total = int(np.ceil((high - low) / layer_height_mm))
    indices = np.unique(np.linspace(0, max(0, total - 1), min(max_layers, total), dtype=int))
    spacing = min(xy_tolerance_mm / 3, layer_height_mm / 2)
    largest = 0.0
    missing = 0
    compared = 0
    for index in indices:
        height = low + (int(index) + 0.5) * layer_height_mm
        a = _section_points(source, dimension, height, spacing, min_island_mm)
        b = _section_points(candidate, dimension, height, spacing, min_island_mm)
        if len(a) == 0 or len(b) == 0:
            if len(a) != len(b):
                missing += 1
            continue
        compared += 1
        largest = max(largest, float(cKDTree(a).query(b)[0].max()),
                      float(cKDTree(b).query(a)[0].max()))
    if not compared:
        raise GeometryError("PRINT_VALIDATION_INCONCLUSIVE: no overlapping printable sections sampled")
    return {"axis": axis, "layer_height_mm": layer_height_mm,
            "xy_tolerance_mm": xy_tolerance_mm,
            "ignored_islands_under_mm": min_island_mm,
            "sampled_layers": len(indices), "total_layers": total,
            "compared_layers": compared, "missing_section_layers": missing,
            "observed_max_outline_error_mm": largest,
            "certified_print_equivalence": False}
