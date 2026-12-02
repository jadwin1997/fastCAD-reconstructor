"""Sampled bidirectional deviation; reports estimates, never a certified maximum."""

from __future__ import annotations

import numpy as np
import trimesh
from OCP.BRep import BRep_Tool
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS

from fastcad.geometry import Mesh


def tessellate(shape: object, deflection: float) -> trimesh.Trimesh:
    BRepMesh_IncrementalMesh(shape, deflection)
    points: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int]] = []
    it = TopExp_Explorer(shape, TopAbs_FACE)
    while it.More():
        face = TopoDS.Face_s(it.Current())
        loc = TopLoc_Location()
        triangles = BRep_Tool.Triangulation_s(face, loc)
        if triangles is None:
            raise ValueError("VALIDATION_INCONCLUSIVE: CAD face has no triangulation")
        transform = loc.Transformation()
        offset = len(points)
        for i in range(1, triangles.NbNodes() + 1):
            p = triangles.Node(i).Transformed(transform)
            points.append((p.X(), p.Y(), p.Z()))
        for i in range(1, triangles.NbTriangles() + 1):
            a, b, c = triangles.Triangle(i).Get()
            faces.append((offset + a - 1, offset + b - 1, offset + c - 1))
        it.Next()
    return trimesh.Trimesh(vertices=np.asarray(points), faces=np.asarray(faces), process=False)


def deviation(shape: object, source: Mesh, resolution: float = 0.001) -> dict[str, float | str]:
    cad = tessellate(shape, resolution)
    original = trimesh.Trimesh(vertices=source.vertices, faces=source.triangles, process=False)

    def points_on_triangles(mesh: trimesh.Trimesh) -> np.ndarray:
        tri = np.asarray(mesh.triangles)
        return np.concatenate((np.asarray(mesh.vertices), tri.mean(axis=1),
                               (tri[:, 0] + tri[:, 1]) / 2,
                               (tri[:, 1] + tri[:, 2]) / 2,
                               (tri[:, 2] + tri[:, 0]) / 2))

    a = points_on_triangles(original)
    b = points_on_triangles(cad)
    source_to_cad = trimesh.proximity.closest_point(cad, a)[1]
    cad_to_source = trimesh.proximity.closest_point(original, b)[1]
    return {"method": "vertex/centroid/edge-midpoint sampled triangle proximity",
            "maximum_is_certified": False, "cad_meshing_deflection_mm": resolution,
            "source_to_cad_max_mm": float(np.max(source_to_cad)),
            "cad_to_source_max_mm": float(np.max(cad_to_source)),
            "approx_symmetric_hausdorff_mm": float(max(np.max(source_to_cad), np.max(cad_to_source))),
            "sampled_rms_mm": float(np.sqrt((np.mean(source_to_cad**2) +
                                               np.mean(cad_to_source**2)) / 2))}
