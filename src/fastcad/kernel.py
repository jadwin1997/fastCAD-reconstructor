"""OCCT construction and STEP round-trip auditing; no triangle-to-face fallback."""

from __future__ import annotations

from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Sewing,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

from fastcad.geometry import GeometryError, Mesh, Segmentation, classify_loops


def count_subshapes(shape: object, kind: object) -> int:
    it = TopExp_Explorer(shape, kind)
    count = 0
    while it.More():
        count += 1
        it.Next()
    return count


def build_solid(mesh: Mesh, segmentation: Segmentation) -> object:
    points = mesh.vertices
    builder = BRep_Builder()
    edges = {}

    def wire(loop: list[int]) -> object:
        made = BRepBuilderAPI_MakeWire()
        for u, v in zip(loop, loop[1:] + loop[:1]):
            key = (min(u, v), max(u, v))
            if key not in edges:
                p, q = points[key[0]], points[key[1]]
                edges[key] = BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float, p)),
                                                     gp_Pnt(*map(float, q))).Edge()
            edge = edges[key]
            if u > v:
                edge = edge.Reversed()
            made.Add(TopoDS.Edge_s(edge))
        if not made.IsDone():
            raise GeometryError("KERNEL_WIRE_FAILED: shared edges cannot form a wire")
        return made.Wire()

    sewing = BRepBuilderAPI_Sewing(1e-6, True, True, True, False)
    for region, loops in enumerate(segmentation.loops):
        normal = segmentation.normals[region]
        offset = segmentation.offsets[region]
        plane = gp_Pln(gp_Pnt(*map(float, normal * offset)), gp_Dir(*map(float, normal)))
        for outer, holes in classify_loops(points, loops, normal):
            face = BRepBuilderAPI_MakeFace(plane, wire(outer), True)
            for hole in holes:
                face.Add(wire(hole))
            if not face.IsDone():
                raise GeometryError("KERNEL_FACE_FAILED: invalid planar boundary")
            sewing.Add(face.Face())
    sewing.Perform()
    sewed = sewing.SewedShape()
    from OCP.TopAbs import TopAbs_SHELL
    shell_it = TopExp_Explorer(sewed, TopAbs_SHELL)
    solids = []
    while shell_it.More():
        shell = TopoDS.Shell_s(shell_it.Current())
        solid_maker = BRepBuilderAPI_MakeSolid(shell)
        solid = solid_maker.Solid()
        if not BRepCheck_Analyzer(solid).IsValid():
            raise GeometryError("KERNEL_INVALID_SOLID: sewn shell is not a valid solid")
        solids.append(solid)
        shell_it.Next()
    if len(solids) != len(segmentation.components):
        raise GeometryError(f"KERNEL_SHELL_MISMATCH: {len(solids)} shells, "
                            f"{len(segmentation.components)} mesh components")
    from OCP.TopoDS import TopoDS_Compound
    if len(solids) == 1:
        return solids[0]
    compound = TopoDS_Compound()
    builder.MakeCompound(compound)
    for solid in solids:
        builder.Add(compound, solid)
    return compound


def properties(shape: object) -> dict[str, float | int | bool]:
    area = GProp_GProps()
    volume = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area)
    BRepGProp.VolumeProperties_s(shape, volume)
    return {"faces": count_subshapes(shape, TopAbs_FACE),
            "solids": count_subshapes(shape, TopAbs_SOLID),
            "area_mm2": area.Mass(), "volume_mm3": volume.Mass(),
            "valid_brep": bool(BRepCheck_Analyzer(shape).IsValid())}


def export_step(shape: object, path: Path) -> dict[str, float | int | bool]:
    original = properties(shape)
    if not original["valid_brep"]:
        raise GeometryError("STEP_INVALID_SOURCE: kernel shape failed BRepCheck")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp.step")
    writer = STEPControl_Writer()
    try:
        if writer.Transfer(shape, STEPControl_AsIs) != IFSelect_RetDone:
            raise GeometryError("STEP_TRANSFER_FAILED")
        if writer.Write(str(temporary)) != IFSelect_RetDone:
            raise GeometryError("STEP_WRITE_FAILED")
        reader = STEPControl_Reader()
        if reader.ReadFile(str(temporary)) != IFSelect_RetDone:
            raise GeometryError("STEP_REIMPORT_FAILED")
        reader.TransferRoots()
        reread = properties(reader.OneShape())
        if (not reread["valid_brep"] or reread["faces"] != original["faces"] or
            reread["solids"] != original["solids"] or
            abs(float(reread["volume_mm3"]) - float(original["volume_mm3"])) >
                max(1e-6, abs(float(original["volume_mm3"])) * 1e-7)):
            raise GeometryError("STEP_ROUNDTRIP_MISMATCH: topology or volume changed")
        temporary.replace(path)
        return reread
    finally:
        temporary.unlink(missing_ok=True)


def read_step(path: Path) -> object:
    reader = STEPControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        raise GeometryError("STEP_READ_FAILED")
    reader.TransferRoots()
    shape = reader.OneShape()
    if not BRepCheck_Analyzer(shape).IsValid():
        raise GeometryError("STEP_INVALID_BREP")
    return shape
