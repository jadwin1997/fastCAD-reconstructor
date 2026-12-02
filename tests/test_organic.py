"""Fast faceted organic baseline: its output is deliberately not freeform CAD."""

from __future__ import annotations

import json

import pytest
import trimesh

from fastcad.cli import main
from fastcad.kernel import properties, read_step


@pytest.mark.parametrize("tolerance,success", [(0.4, True), (1e-7, False)])
def test_faceted_solid_with_tolerance(tmp_path, capsys, tolerance, success):
    source = tmp_path / "sphere.stl"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    output = tmp_path / "organic.step"
    code = main(["organic", str(source), "--units", "mm", "--max-faces", "1500",
                 "--max-deviation", str(tolerance), "--output", str(output)])
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    if success:
        assert code == 0, report
        assert report["output_level"] == "faceted_boundary"
        assert report["observed_vertex_surface_error_mm"] <= tolerance
        assert report["error_is_certified_surface_maximum"] is False
        assert properties(read_step(output))["solids"] == 1
        assert properties(read_step(output))["faces"] == 1500
    else:
        assert code != 0
        assert "ORGANIC_TOLERANCE_UNMET" in report["diagnostics"][0]
        assert not output.exists()


def test_organic_rejects_open_mesh(tmp_path, capsys):
    source = tmp_path / "open.stl"
    mesh = trimesh.creation.box()
    mesh.update_faces([True] * (len(mesh.faces) - 1) + [False])
    mesh.export(source)
    output = tmp_path / "open.step"
    assert main(["organic", str(source), "--units", "mm", "--max-deviation", "0.3",
                 "--output", str(output)]) != 0
    assert "ORGANIC_TOPOLOGY" in capsys.readouterr().out
    assert not output.exists()


def test_organic_promotes_genuine_sphere_with_print_checks(tmp_path, capsys):
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Sphere
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    source = tmp_path / "round.stl"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    output = tmp_path / "round.step"
    assert main(["organic", str(source), "--units", "mm", "--try-primitives",
                 "--layer-height", "0.2", "--xy-tolerance", "0.3", "--print-axis", "z",
                 "--max-deviation", "0.3", "--output", str(output)]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["method"] == "whole_analytical_sphere"
    assert report["primitives_used"] == ["sphere"]
    assert report["print_validation"]["observed_max_outline_error_mm"] < 0.3
    assert report["print_validation"]["sampled_layers"] >= 20
    solid = read_step(output)
    assert properties(solid)["faces"] == 1
    face = TopExp_Explorer(solid, TopAbs_FACE)
    assert BRepAdaptor_Surface(TopoDS.Face_s(face.Current())).GetType() == GeomAbs_Sphere


def test_print_section_check_detects_changed_outline():
    import pyvista as pv

    from fastcad.printcheck import compare_layers

    source = pv.Box(bounds=(-5, 5, -5, 5, -1.5, 1.5)).triangulate()
    candidate = source.copy()
    candidate.translate((1, 0, 0), inplace=True)
    result = compare_layers(source, candidate, 0.2, 0.3, "z")
    assert result["observed_max_outline_error_mm"] > 0.9
    assert result["certified_print_equivalence"] is False


def test_cube_corners_must_not_be_mistaken_for_sphere(tmp_path, capsys):
    source = tmp_path / "cube.stl"
    trimesh.creation.box(extents=(10, 10, 10)).export(source)
    target = tmp_path / "cube.step"
    assert main(["organic", str(source), "--units", "mm", "--try-primitives",
                 "--max-deviation", "0.3", "--output", str(target)]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["primitives_used"] == []
    assert properties(read_step(target))["faces"] == 12


def test_preflight_reports_face_budget_without_writing_step(tmp_path, capsys):
    source = tmp_path / "sphere.stl"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    preview = tmp_path / "preview.vtp"
    assert main(["organic-preflight", str(source), "--units", "mm", "--faces", "1500",
                 "--max-deviation", "0.4", "--preview", str(preview)]) == 0
    result = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert result["status"] == "success"
    assert result["candidate_topology"] == "topology_preserved"
    assert result["candidate_status"] == "eligible_for_step"
    assert result["requested_faces"] == result["faces"] == 1500
    assert result["observed_vertex_surface_error_mm"] <= 0.4
    assert preview.is_file()
    assert not list(tmp_path.glob("*.step"))


def test_constrained_reducer_preserves_torus_topology(tmp_path, capsys):
    from fastcad.geometry import GeometryError
    from fastcad.organic import _preserving_candidate

    source = tmp_path / "torus.stl"
    trimesh.creation.torus(major_radius=5, minor_radius=2,
                           major_sections=96, minor_sections=48).export(source)
    try:
        import pyvista as pv

        _preserving_candidate(pv.read(source), 1500)
    except (ImportError, ValueError, GeometryError) as exc:
        if "TOPOLOGY_BACKEND_UNAVAILABLE" in str(exc) or isinstance(exc, ImportError):
            pytest.skip(f"Optional topology backend unavailable: {exc}")
        raise
    assert main(["organic-preflight", str(source), "--units", "mm", "--faces", "1500",
                 "--max-deviation", "1.0", "--strategy", "preserve"]) == 0
    result = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert result["method"] == "meshlab_topology_preserving"
    assert result["candidate_topology"] == "topology_preserved"
    assert result["source_euler"] == 0


def test_constrained_reducer_must_not_exceed_budget(tmp_path, capsys, monkeypatch):
    source = tmp_path / "sphere.stl"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    monkeypatch.setattr("fastcad.organic._preserving_candidate", lambda mesh, budget: mesh)
    assert main(["organic-preflight", str(source), "--units", "mm", "--faces", "1500",
                 "--strategy", "preserve"]) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert report["candidate_topology"] == report["candidate_status"] == "budget_unmet"
    assert report["faces"] > report["requested_faces"]
    output = tmp_path / "too-large.step"
    assert main(["organic", str(source), "--units", "mm", "--max-faces", "1500",
                 "--strategy", "preserve", "--output", str(output)]) != 0
    assert not output.exists()
