"""Editable operation recipes for the two supported cylindrical families."""

from __future__ import annotations

from typing import Any

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

from fastcad.fitting import CylinderFit
from fastcad.geometry import GeometryError, Mesh, Segmentation, classify_loops


def make_recipe(mesh: Mesh, regions: Segmentation, fit: CylinderFit, kind: str
                ) -> dict[str, Any]:
    """Capture measured parameters without relying on source mesh for replay."""
    axis = np.asarray(fit.axis)
    points = mesh.vertices
    if kind == "right_circular_cylinder":
        start = np.asarray(fit.center) + axis * float(np.min((points - fit.center) @ axis))
        height = float(np.ptp(points @ axis))
        return {"schema": 1, "kind": kind, "axis": axis.tolist(), "origin": start.tolist(),
                "height_mm": height, "radius_mm": fit.radius_mm,
                "history": ["native_cylinder"]}
    if kind == "prismatic_through_bore":
        faces = mesh.triangles
        cross = np.cross(points[faces[:, 1]] - points[faces[:, 0]],
                         points[faces[:, 2]] - points[faces[:, 0]])
        support = np.bincount(regions.labels, weights=np.linalg.norm(cross, axis=1) / 2,
                              minlength=len(regions.normals))
        first = int(np.argmax(support))
        base_axis = -regions.normals[first]
        profile = classify_loops(points, regions.loops[first], regions.normals[first])[0][0]
        base = points[profile[0]]
        center = np.asarray(fit.center) + base_axis * float((base - fit.center) @ base_axis)
        return {"schema": 1, "kind": kind, "axis": base_axis.tolist(),
                "origin": center.tolist(), "height_mm": float(np.ptp(points @ base_axis)),
                "radius_mm": fit.radius_mm, "profile_mm": points[profile].tolist(),
                "history": ["extrude_profile", "subtract_through_cylinder"]}
    raise GeometryError(f"RECIPE_UNSUPPORTED: {kind}")


def replay(recipe: dict[str, Any], radius_override: float | None = None) -> object:
    """Rebuild the supported operation history with a changed radius if requested."""
    try:
        if recipe["schema"] != 1:
            raise ValueError("unknown schema")
        kind = recipe["kind"]
        axis = np.asarray(recipe["axis"], dtype=float)
        origin = np.asarray(recipe["origin"], dtype=float)
        height = float(recipe["height_mm"])
        radius = float(recipe["radius_mm"] if radius_override is None else radius_override)
        if (axis.shape != (3,) or origin.shape != (3,) or not np.isfinite(axis).all() or
            not np.isfinite(origin).all() or abs(np.linalg.norm(axis) - 1) > 1e-6 or
            not np.isfinite(height + radius) or min(height, radius) <= 0):
            raise ValueError("invalid axis, location, height or radius")
        if kind == "right_circular_cylinder":
            shape = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*map(float, origin)),
                                                    gp_Dir(*map(float, axis))),
                                               radius, height).Shape()
        elif kind == "prismatic_through_bore":
            profile = np.asarray(recipe["profile_mm"], dtype=float)
            if profile.ndim != 2 or profile.shape[1] != 3 or len(profile) < 3 or not np.isfinite(profile).all():
                raise ValueError("invalid base profile")
            polygon = BRepBuilderAPI_MakePolygon()
            for vertex in profile:
                polygon.Add(gp_Pnt(*map(float, vertex)))
            polygon.Close()
            if not polygon.IsDone():
                raise ValueError("invalid profile wire")
            base = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(polygon.Wire(), True).Face(),
                                        gp_Vec(*map(float, axis * height))).Shape()
            margin = max(height * 1e-4, 1e-5)
            tool = BRepPrimAPI_MakeCylinder(
                gp_Ax2(gp_Pnt(*map(float, origin - axis * margin)),
                       gp_Dir(*map(float, axis))), radius, height + 2 * margin).Shape()
            operation = BRepAlgoAPI_Cut(base, tool)
            operation.Build()
            if not operation.IsDone():
                raise ValueError("cylindrical cut failed")
            shape = operation.Shape()
        else:
            raise ValueError("unsupported feature history")
        if not BRepCheck_Analyzer(shape).IsValid():
            raise ValueError("edited shape is not a valid B-rep")
        return shape
    except (KeyError, TypeError, ValueError, RuntimeError) as exc:
        raise GeometryError(f"RECIPE_REPLAY_FAILED: {exc}") from exc
