"""Inspection-first command-line pipeline."""

from __future__ import annotations

import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

from fastcad.analytic import analytic_solid
from fastcad.geometry import GeometryError, load_mesh, orient_and_adjacency, planar_regions
from fastcad.kernel import build_solid, export_step, properties, read_step
from fastcad.recipe import make_recipe, replay
from fastcad.validation import deviation


def run(args: argparse.Namespace) -> dict[str, object]:
    start = time.perf_counter()
    if args.command == "organic":
        from fastcad.organic import convert_faceted

        organic_report = convert_faceted(args.input, args.units, args.max_deviation, args.output,
                                         args.max_faces, args.layer_height, args.xy_tolerance,
                                         args.print_axis, args.try_primitives, args.min_print_island,
                                         args.strategy)
        organic_report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return organic_report
    if args.command == "organic-preflight":
        from fastcad.organic import preflight

        return preflight(args.input, args.units, args.faces, args.max_deviation,
                         args.strategy, args.preview)
    if args.command == "replay":
        recipe = json.loads(args.input.read_text())
        shape = replay(recipe, args.radius)
        details = export_step(shape, args.output)
        return {"status": "success", "output_level": "parametric_recipe",
                "output": str(args.output), "radius_mm": float(
                    recipe["radius_mm"] if args.radius is None else args.radius),
                "operation_history": recipe["history"], **details,
                "elapsed_s": time.perf_counter() - start}
    if args.command == "validate":
        shape = read_step(args.input)
        result: dict[str, object] = dict(properties(shape))
        if args.reference is not None:
            reference = load_mesh(args.reference, args.units)
            estimates = deviation(shape, reference, min(args.max_deviation / 10, 0.001))
            result["deviation"] = estimates
            result["reference_triangles"] = reference.source_triangles
            if estimates["approx_symmetric_hausdorff_mm"] > args.max_deviation:
                raise GeometryError("GEOMETRIC_DEVIATION_EXCEEDED: STEP differs from reference")
        result["status"] = "success"
        result["elapsed_s"] = time.perf_counter() - start
        return result
    mesh = load_mesh(args.input, args.units)
    neighbors, components = orient_and_adjacency(mesh)
    result = {"status": "success", "input_triangles": mesh.source_triangles,
              "vertices": len(mesh.vertices), "components": len(components),
              "units": "mm", "input_units": args.units, "output_level": "analysis"}
    if args.command != "inspect":
        seg = planar_regions(mesh, neighbors, components, args.max_deviation / 4)
        result["planar_regions"] = len(seg.loops)
        result["region_triangle_counts"] = np.bincount(seg.labels).tolist()
        if args.artifacts is not None:
            args.artifacts.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(args.artifacts / "segmentation.npz", vertices=mesh.vertices,
                                triangles=mesh.triangles, labels=seg.labels, normals=seg.normals,
                                offsets=seg.offsets)
            result["artifacts"] = [str(args.artifacts / "segmentation.npz")]
        if args.command == "reconstruct":
            recipe_data = None
            if args.model_family == "analytic":
                if args.intent != "cad-origin":
                    raise GeometryError("INTENT_REQUIRED: analytic curves require --intent cad-origin")
                shape, fit, geometry_type = analytic_solid(mesh, seg, args.max_deviation / 4)
                result["analytical_surface"] = geometry_type
                result["cylinder_radius_mm"] = fit.radius_mm
                result["cylinder_fit_max_vertex_residual_mm"] = fit.maximum_vertex_residual_mm
                result["curvature_intent"] = "explicit CAD-origin assumption"
                if geometry_type == "prismatic_through_bore":
                    result["feature_kind"] = "through_hole"
                    result["feature_diameter_mm"] = fit.radius_mm * 2
                    result["feature_depth_mm"] = float(np.ptp(mesh.vertices @ np.asarray(fit.axis)))
                if args.recipe_out is not None:
                    recipe_data = make_recipe(mesh, seg, fit, geometry_type)
                    recreated = properties(replay(recipe_data))
                    current = properties(shape)
                    if (recreated["faces"] != current["faces"] or
                        abs(float(recreated["volume_mm3"]) - float(current["volume_mm3"])) > 1e-5):
                        raise GeometryError("RECIPE_REPLAY_FAILED: initial history differs from output")
            else:
                shape = build_solid(mesh, seg)
            estimates = deviation(shape, mesh, min(args.max_deviation / 10, 0.001))
            if estimates["approx_symmetric_hausdorff_mm"] > args.max_deviation:
                raise GeometryError("GEOMETRIC_DEVIATION_EXCEEDED: sampled surfaces differ "
                                    f"by {estimates['approx_symmetric_hausdorff_mm']:.6g} mm")
            details = properties(shape)
            original_mesh = __import__("trimesh").Trimesh(vertices=mesh.vertices,
                                                           faces=mesh.triangles, process=False)
            mesh_volume = abs(float(original_mesh.volume))
            if abs(float(details["volume_mm3"]) - mesh_volume) > (
                    2 * float(original_mesh.area) * args.max_deviation):
                raise GeometryError("VOLUME_DEVIATION_EXCEEDED")
            details = export_step(shape, args.output)
            result.update(details)
            result["output_level"] = "analytical_boundary"
            result["face_count_reduction"] = 1 - int(details["faces"]) / len(mesh.triangles)
            result["output"] = str(args.output)
            result["mesh_volume_mm3"] = mesh_volume
            result["volume_deviation_mm3"] = abs(float(details["volume_mm3"]) - mesh_volume)
            result["deviation"] = estimates
            if recipe_data is not None:
                args.recipe_out.parent.mkdir(parents=True, exist_ok=True)
                args.recipe_out.write_text(json.dumps(recipe_data, indent=2) + "\n")
                result["recipe"] = str(args.recipe_out)
    result["elapsed_s"] = time.perf_counter() - start
    result["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="fastcad", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("inspect", "segment", "reconstruct", "validate", "organic",
                    "organic-preflight"):
        sub = commands.add_parser(command)
        sub.add_argument("input", type=Path)
        if command != "validate":
            sub.add_argument("--units", choices=("mm", "cm", "m", "in"), required=True)
        else:
            sub.add_argument("--reference", type=Path)
            sub.add_argument("--units", choices=("mm", "cm", "m", "in"), default="mm")
            sub.add_argument("--max-deviation", type=float, default=0.01)
        if command in ("segment", "reconstruct", "organic", "organic-preflight"):
            sub.add_argument("--max-deviation", type=float,
                             default=0.3 if command.startswith("organic") else 0.01,
                             help="Maximum observed vertex-to-surface distance in mm "
                             "(organic), or declared deviation (other commands)")
            if command != "organic":
                sub.add_argument("--artifacts", type=Path)
        if command == "reconstruct":
            sub.add_argument("--model-family", choices=("polyhedral", "analytic"), required=True)
            sub.add_argument("--intent", choices=("conservative", "cad-origin"),
                             default="conservative")
            sub.add_argument("--output", type=Path, required=True)
            sub.add_argument("--recipe-out", type=Path,
                             help="Save an editable recipe for supported analytical families")
        if command == "organic":
            sub.add_argument("--max-faces", type=int, default=6000,
                             help="Maximum faceted CAD faces; default 6000")
            sub.add_argument("--layer-height", type=float,
                             help="Print layer height in mm; enables sampled print-section checks")
            sub.add_argument("--xy-tolerance", type=float,
                             help="Maximum sampled 2D section difference in mm (default: max deviation)")
            sub.add_argument("--print-axis", choices=("x", "y", "z"), default="z",
                             help="Axis normal to print layers in the existing STL orientation")
            sub.add_argument("--try-primitives", action="store_true",
                             help="Use a single sphere only for a globally near-spherical closed shell")
            sub.add_argument("--min-print-island", type=float, default=0.0,
                             help="Ignore isolated cross-section islands smaller than this mm "
                             "in both XY axes; 0 keeps all")
            sub.add_argument("--output", type=Path, required=True)
        if command in ("organic", "organic-preflight"):
            sub.add_argument("--strategy", choices=("auto", "fast", "preserve"),
                             default="auto", help="Auto tries topology-preserving MeshLab when needed")
        if command == "organic-preflight":
            sub.add_argument("--faces", type=int, required=True,
                             help="Candidate triangle budget to inspect (not guaranteed)")
            sub.add_argument("--preview", type=Path,
                             help="Optional VTP mesh preview; no STEP is exported")
        sub.add_argument("--report", type=Path)
    replay_parser = commands.add_parser("replay")
    replay_parser.add_argument("input", type=Path, help="JSON recipe exported by reconstruct")
    replay_parser.add_argument("--radius", type=float, help="Edited cylinder or bore radius in mm")
    replay_parser.add_argument("--output", type=Path, required=True)
    replay_parser.add_argument("--report", type=Path)
    args = parser.parse_args(argv)
    try:
        if hasattr(args, "max_deviation") and args.max_deviation <= 0:
            raise GeometryError("INVALID_TOLERANCE: max deviation must be positive")
        result = run(args)
        exit_code = 0
    except (GeometryError, OSError, ValueError) as exc:
        result = {"status": "failed", "diagnostics": [str(exc)]}
        exit_code = 3 if isinstance(exc, (OSError, ValueError)) and not isinstance(exc, GeometryError) else 4
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
