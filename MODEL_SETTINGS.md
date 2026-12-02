# Settings for the seven local STLs

Tested 2026-12-02 with the current FastCAD CLI (the same worker used by the GUI). **STL files do not specify units:** these runs assumed **mm**. Confirm the units and dimensions before using any output. Geometry files are local only and are excluded from GitHub.

In the GUI, open the named STL, choose **STL units: mm**, set the listed **Geometry assumption**, **Max deviation**, and (for organic models) **Max CAD faces**. Use **Preview face budget · no STEP** to inspect another budget before exporting. `auto` is the GUI's organic reduction strategy; MeshLab is used when VTK changes topology. Install with `uv sync --locked --extra gui --extra topology` and, on Ubuntu/Debian, `sudo apt install libopengl0` to enable that fallback.

| STL | Geometry assumption | Max CAD faces | Max deviation | Actual STEP faces | Observed error | Result |
|---|---|---:|---:|---:|---:|---|
| `Pot_aloe_5.stl` | Organic fast · faceted STEP | 3,000 | 0.3 mm | 3,000 | 0.289 mm | Valid STEP, VTK reducer |
| `Skull+cut+Garden+with+Stake.stl` | **Unsupported source** | — | — | — | — | Rejected: odd Euler number (−293); inspect/repair vertex topology before conversion |
| `audio interface holder.stl` | Planar polyhedron | Not applicable | 0.01 mm | 175 | ~3.09 × 10⁻¹¹ mm | Valid analytical planar STEP (730 input triangles) |
| `deer_skull_repaired.stl` | Organic fast · faceted STEP | 6,000 | **1.1 mm** | 6,000 | **1.085 mm** | Valid STEP, MeshLab reducer; **0.3 mm does not pass** |
| `dinosaur_3mf.stl` | Organic fast · faceted STEP | 6,000 | 0.3 mm | 6,000 | 0.243 mm | Valid STEP, MeshLab reducer |
| `tree_stump.stl` | Organic fast · faceted STEP | 3,000 | 0.3 mm | 3,000 | 0.225 mm | Valid STEP, VTK reducer |
| `tusk.stl` | Organic fast · faceted STEP | 1,500 | 0.3 mm | 1,500 | 0.050 mm | Valid STEP, VTK reducer |

Each successful setting was **actually exported and STEP-reimported**, with a valid B-rep, into `/tmp/opencode/model-settings-*.step`; the audio holder check was exported to `/tmp/opencode/audio-holder-check.step`. These temporary checks did not modify any local STL or existing STEP. Face counts are the achieved counts, not just requested targets. For reference, 1,500-face aloe measured 0.517 mm, 1,500-face stump 0.323 mm, and 3,000-face dinosaur 0.395 mm; they fail the stated 0.3 mm tolerance. The deer measured 1.085 mm at 6,000 faces; **1.1 mm is a loose tolerance**, not a claim that fine detail survives. The garden skull has no reliable setting in this build; increasing the budget or tolerance will not fix the invalid source topology.

To reproduce an organic export with your own destination, substitute a row's filename, budget and tolerance:

```bash
uv run --extra gui --extra topology fastcad organic 'Pot_aloe_5.stl' \
  --units mm --strategy auto --max-faces 3000 --max-deviation 0.3 \
  --output out/pot-aloe.step --report out/pot-aloe.report.json
```

For the audio holder, select **Planar polyhedron** or run:

```bash
uv run fastcad reconstruct 'audio interface holder.stl' --units mm \
  --model-family polyhedral --max-deviation 0.01 \
  --output out/audio-holder.step
```

These are **sampled** shape-error measurements, not certified maximum surface deviation or proof that every anatomical detail remains. Organic exports have one **planar triangular CAD face per retained triangle**, not smooth editable primitives. No print-equivalence claim is made; print-aware settings were not evaluated in these runs. Always verify critical dimensions and slicer results for your intended use.
