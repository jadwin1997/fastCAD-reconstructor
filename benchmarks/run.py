"""Reproducible subprocess benchmark for supported planar and cylindrical solids."""

from __future__ import annotations

import argparse
import json
import platform
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

import trimesh


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--subdivisions", type=int, default=3)
    parser.add_argument("--family", choices=("box", "cylinder", "bore"), default="box")
    parser.add_argument("--sections", type=int, default=128)
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.subdivisions < 0 or args.repeat < 1:
        parser.error("subdivisions must be >=0 and repeat >=1")
    if args.family == "box":
        mesh = trimesh.creation.box(extents=(20, 11, 7))
        for _ in range(args.subdivisions):
            mesh = mesh.subdivide()
    elif args.family == "cylinder":
        mesh = trimesh.creation.cylinder(radius=4, height=12, sections=args.sections)
    else:
        import cadquery as cq

        model = cq.Workplane("XY").box(20, 15, 4).faces(">Z").workplane().hole(8)
        with tempfile.TemporaryDirectory() as fixture_dir:
            fixture = Path(fixture_dir) / "fixture.stl"
            cq.exporters.export(model, str(fixture), tolerance=0.002, angularTolerance=0.05)
            mesh = trimesh.load(fixture, force="mesh", process=False)
    with tempfile.TemporaryDirectory() as location:
        root = Path(location)
        source = root / "source.stl"
        mesh.export(source)
        results = []
        for i in range(args.repeat + 1):
            cmd = [sys.executable, "-m", "fastcad.cli", "reconstruct", str(source),
                   "--units", "mm", "--model-family",
                   "polyhedral" if args.family == "box" else "analytic",
                   "--max-deviation", "0.04" if args.family == "bore" else "0.02",
                   "--output", str(root / "result.step")]
            if args.family != "box":
                cmd.extend(["--intent", "cad-origin"])
            execution = subprocess.run(cmd, capture_output=True, text=True, check=False)
            parsed = json.loads(execution.stdout.strip().splitlines()[-1])
            if execution.returncode or parsed["status"] != "success":
                raise RuntimeError(f"run {i} failed: {parsed} {execution.stderr}")
            if i:
                results.append(parsed)
    elapsed = [r["elapsed_s"] for r in results]
    summary = {"family": args.family, "input_triangles": len(mesh.faces),
               "subdivisions": args.subdivisions if args.family == "box" else None,
               "repeat": args.repeat, "warmup_excluded": True,
               "median_elapsed_s": statistics.median(elapsed),
               "min_elapsed_s": min(elapsed), "max_elapsed_s": max(elapsed),
               "peak_rss_kib_max": max(r["peak_rss_kib"] for r in results),
               "faces": results[0]["faces"], "solids": results[0]["solids"],
               "valid_brep": results[0]["valid_brep"],
               "face_count_reduction": results[0]["face_count_reduction"],
               "volume_deviation_mm3": max(r["volume_deviation_mm3"] for r in results),
               "sampled_hausdorff_mm": max(r["deviation"]["approx_symmetric_hausdorff_mm"]
                                            for r in results),
               "machine": {"platform": platform.platform(), "processor": platform.processor(),
                           "python": platform.python_version()}, "runs": results}
    text = json.dumps(summary, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
