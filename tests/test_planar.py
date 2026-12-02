from pathlib import Path

import numpy as np
import pytest
import trimesh

from fastcad.cli import main
from fastcad.geometry import GeometryError, load_mesh, orient_and_adjacency, planar_regions
from fastcad.kernel import build_solid, export_step, properties, read_step


def stl(tmp_path: Path, mesh: trimesh.Trimesh) -> Path:
    path = tmp_path / "part.stl"
    mesh.export(path)
    return path


def test_box_six_analytic_faces_and_step_roundtrip(tmp_path):
    path = stl(tmp_path, trimesh.creation.box(extents=[20, 11, 7]))
    mesh = load_mesh(path, "mm")
    neighbors, components = orient_and_adjacency(mesh)
    segmentation = planar_regions(mesh, neighbors, components, 0.0025)
    assert len(segmentation.loops) == 6
    solid = build_solid(mesh, segmentation)
    before = properties(solid)
    assert before["valid_brep"]
    assert before["faces"] == 6
    assert before["solids"] == 1
    assert abs(before["volume_mm3"] - 1540) < 1e-6
    out = tmp_path / "part.step"
    exported = export_step(solid, out)
    assert exported["faces"] == 6
    reread = read_step(out)
    assert properties(reread)["solids"] == 1
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Plane
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    faces = TopExp_Explorer(reread, TopAbs_FACE)
    while faces.More():
        assert BRepAdaptor_Surface(TopoDS.Face_s(faces.Current())).GetType() == GeomAbs_Plane
        faces.Next()


def test_cli(tmp_path, capsys):
    input_path = stl(tmp_path, trimesh.creation.box(extents=[2, 3, 4]))
    out = tmp_path / "out.step"
    assert main(["reconstruct", str(input_path), "--units", "mm", "--model-family",
                 "polyhedral", "--output", str(out)]) == 0
    assert out.is_file()
    assert '"faces": 6' in capsys.readouterr().out


def test_open_mesh_is_rejected(tmp_path):
    box = trimesh.creation.box()
    box.update_faces(np.arange(len(box.faces) - 1))
    mesh = load_mesh(stl(tmp_path, box), "mm")
    with pytest.raises(GeometryError, match="NONMANIFOLD_OR_OPEN_MESH"):
        orient_and_adjacency(mesh)


def test_winding_recovery(tmp_path):
    box = trimesh.creation.box()
    box.faces[0] = box.faces[0][::-1]
    mesh = load_mesh(stl(tmp_path, box), "mm")
    neighbors, components = orient_and_adjacency(mesh)
    assert len(planar_regions(mesh, neighbors, components, 0.0025).loops) == 6


def test_concave_extrusion_and_polygonal_hole(tmp_path):
    import cadquery as cq

    outline = [(0, 0), (20, 0), (20, 5), (5, 5), (5, 20), (0, 20)]
    concave = cq.Workplane("XY").polyline(outline).close().extrude(4)
    block = cq.Workplane("XY").box(20, 15, 4).faces(">Z").workplane().rect(3, 5).cutThruAll()
    for model, expected_faces, volume in ((concave, 8, 700), (block, 10, 1140)):
        path = tmp_path / "part.stl"
        cq.exporters.export(model, str(path))
        mesh = load_mesh(path, "mm")
        neighbors, components = orient_and_adjacency(mesh)
        solid = build_solid(mesh, planar_regions(mesh, neighbors, components, 0.0025))
        stats = properties(solid)
        assert stats["valid_brep"] and stats["faces"] == expected_faces
        assert abs(stats["volume_mm3"] - volume) < 1e-6


def test_disconnected_boxes(tmp_path):
    first = trimesh.creation.box(extents=(2, 3, 4))
    second = first.copy()
    second.apply_translation((10, 0, 0))
    mesh = load_mesh(stl(tmp_path, trimesh.util.concatenate([first, second])), "mm")
    neighbors, components = orient_and_adjacency(mesh)
    solid = build_solid(mesh, planar_regions(mesh, neighbors, components, 0.0025))
    assert properties(solid)["solids"] == 2


def test_units_are_explicit(tmp_path):
    path = stl(tmp_path, trimesh.creation.box(extents=(1, 1, 1)))
    assert np.ptp(load_mesh(path, "in").vertices[:, 0]) == pytest.approx(25.4)
    with pytest.raises(GeometryError, match="INPUT_UNITS_REQUIRED"):
        load_mesh(path, "unknown")


def test_ascii_stl(tmp_path):
    box = trimesh.creation.box(extents=(2, 3, 4))
    path = tmp_path / "ascii.stl"
    path.write_text(box.export(file_type="stl_ascii"))
    mesh = load_mesh(path, "mm")
    assert mesh.source_triangles == 12
    neighbors, components = orient_and_adjacency(mesh)
    assert len(planar_regions(mesh, neighbors, components, 0.0025).loops) == 6


def test_rotated_independently_meshed_box(tmp_path):
    box = trimesh.creation.box(extents=(8, 5, 3))
    transform = trimesh.transformations.rotation_matrix(0.37, [1, 2, 3])
    box.apply_transform(transform)
    mesh = load_mesh(stl(tmp_path, box), "mm")
    neighbors, components = orient_and_adjacency(mesh)
    solid = build_solid(mesh, planar_regions(mesh, neighbors, components, 0.0025))
    assert properties(solid)["faces"] == 6
    assert properties(solid)["volume_mm3"] == pytest.approx(120, abs=1e-4)


def test_nested_shell_does_not_become_two_solids(tmp_path):
    outer = trimesh.creation.box(extents=(10, 10, 10))
    inner = trimesh.creation.box(extents=(2, 2, 2))
    mesh = load_mesh(stl(tmp_path, trimesh.util.concatenate([outer, inner])), "mm")
    with pytest.raises(GeometryError, match="NESTED_SHELLS_UNSUPPORTED"):
        orient_and_adjacency(mesh)
