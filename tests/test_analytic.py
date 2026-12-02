import json
import math

import pytest
import trimesh
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

from fastcad.cli import main
from fastcad.kernel import properties, read_step


def test_reconstruct_real_cylindrical_step(tmp_path, capsys):
    cylinder = trimesh.creation.cylinder(radius=4, height=12, sections=128)
    cylinder.apply_transform(trimesh.transformations.rotation_matrix(0.23, [2, 3, 4]))
    stl = tmp_path / "round.stl"
    cylinder.export(stl)
    step = tmp_path / "round.step"
    assert main(["reconstruct", str(stl), "--units", "mm", "--model-family", "analytic",
                 "--intent", "cad-origin", "--max-deviation", "0.02", "--output",
                 str(step)]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["cylinder_radius_mm"] == pytest.approx(4, abs=1e-4)
    assert report["deviation"]["approx_symmetric_hausdorff_mm"] < 0.02
    shape = read_step(step)
    assert properties(shape)["faces"] == 3
    faces = TopExp_Explorer(shape, TopAbs_FACE)
    cylinder_faces = 0
    while faces.More():
        cylinder_faces += (BRepAdaptor_Surface(TopoDS.Face_s(faces.Current())).GetType() ==
                           GeomAbs_Cylinder)
        faces.Next()
    assert cylinder_faces == 1


def test_analytic_geometry_requires_explicit_intent(tmp_path, capsys):
    stl = tmp_path / "round.stl"
    trimesh.creation.cylinder(radius=4, height=12, sections=64).export(stl)
    step = tmp_path / "unapproved.step"
    assert main(["reconstruct", str(stl), "--units", "mm", "--model-family", "analytic",
                 "--max-deviation", "0.02", "--output", str(step)]) != 0
    assert "INTENT_REQUIRED" in capsys.readouterr().out
    assert not step.exists()


def test_non_circular_extrusion_rejected(tmp_path, capsys):
    ellipse = trimesh.creation.cylinder(radius=4, height=12, sections=128)
    ellipse.vertices[:, 0] *= 1.3
    stl = tmp_path / "elliptical.stl"
    ellipse.export(stl)
    step = tmp_path / "bad.step"
    assert main(["reconstruct", str(stl), "--units", "mm", "--model-family", "analytic",
                 "--intent", "cad-origin", "--max-deviation", "0.02", "--output",
                 str(step)]) != 0
    assert "ANALYTIC_UNSUPPORTED" in capsys.readouterr().out or not step.exists()
    assert not step.exists()


def test_prismatic_plate_through_hole_analytical_step(tmp_path, capsys):
    import cadquery as cq

    model = cq.Workplane("XY").box(20, 15, 4).faces(">Z").workplane().hole(8)
    stl = tmp_path / "plate.stl"
    cq.exporters.export(model, str(stl), tolerance=0.002, angularTolerance=0.05)
    step = tmp_path / "plate.step"
    assert main(["reconstruct", str(stl), "--units", "mm", "--model-family", "analytic",
                 "--intent", "cad-origin", "--max-deviation", "0.04", "--output",
                 str(step)]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["feature_kind"] == "through_hole"
    assert report["feature_diameter_mm"] == pytest.approx(8, abs=1e-4)
    assert report["feature_depth_mm"] == pytest.approx(4, abs=1e-4)
    assert properties(read_step(step))["faces"] == 7


def test_analytical_recipe_replays_edited_through_bore(tmp_path, capsys):
    import cadquery as cq

    model = cq.Workplane("XY").box(20, 15, 4).faces(">Z").workplane().hole(8)
    stl = tmp_path / "original.stl"
    cq.exporters.export(model, str(stl), tolerance=0.002, angularTolerance=0.05)
    recipe = tmp_path / "history.json"
    assert main(["reconstruct", str(stl), "--units", "mm", "--model-family", "analytic",
                 "--intent", "cad-origin", "--max-deviation", "0.04", "--output",
                 str(tmp_path / "original.step"), "--recipe-out", str(recipe)]) == 0
    assert json.loads(recipe.read_text())["history"] == ["extrude_profile", "subtract_through_cylinder"]
    target = tmp_path / "edited.step"
    assert main(["replay", str(recipe), "--radius", "4.4", "--output", str(target)]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["output_level"] == "parametric_recipe"
    assert properties(read_step(target))["faces"] == 7
    assert properties(read_step(target))["volume_mm3"] == pytest.approx(
        1200 - math.pi * 4.4**2 * 4, abs=1e-5)
