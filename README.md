# FastCAD Reconstructor

Reconstruct supported **planar polyhedra, capped circular cylinders and prisms with one axial through-hole** as compact analytical STEP solids. A separate organic workflow creates validated **faceted** STEP solids, not smooth reconstructed surfaces. See [PLAN.md](PLAN.md) for the target architecture and [FINAL_REPORT.md](FINAL_REPORT.md) for verified coverage.

## Install

Python 3.12 and [uv](https://docs.astral.sh/uv/) are recommended. On Linux x86-64:

```bash
uv sync --extra dev
uv run fastcad --help
```

For the desktop GUI (requires a working graphical session and OpenGL):

```bash
uv sync --locked --extra dev --extra gui --extra topology
uv run --extra gui --extra topology fastcad-gui
```

On Linux, MeshLab's optional `pymeshlab` filter also needs the system `libOpenGL.so.0` library (Ubuntu/Debian: `sudo apt install libopengl0`). Without it, the fast reducer still works on suitable meshes; if it changes topology, the app **rejects export** and reports the missing backend instead of accepting the damaged mesh. For a GUI without this fallback, install only `--extra gui`.

Open an STL, choose its units and geometry assumption, then preview or reconstruct. The left viewport shows source mesh or color-coded planar regions; the right viewport shows a **mesh-only budget preview** or reimported STEP tessellation. For a supported cylinder or through-bore, adjust the detected radius and use **Apply edited radius to new STEP**. The GUI runs the CLI pipeline in a subprocess, supports cancellation and saves settings, including the organic face budget, as JSON.

### Experimental organic workflow

Select **Organic fast · faceted STEP** in the GUI. Set **Max CAD faces** with the face-budget slider or numeric field, independently of the millimetre deviation setting. Click **Preview face budget · no STEP** to see input/requested/achieved triangle counts, candidate topology, sampled distance and tolerance outcome before exporting. The numeric budget is a ceiling, **not** a guarantee that the reducer will reach it or pass the deviation test. The exporter may try smaller budgets first; it reports the achieved STEP face count and the requested ceiling. For very large budgets the GUI warns before exporting. A preview that passes its mesh checks is **not** proof that STEP sewing and reimport will succeed.

The `auto` strategy tries fast VTK reduction first; if it breaks mesh topology, it tries optional MeshLab topology-preserving quadric reduction. The CLI also offers `--strategy fast` and `--strategy preserve` for explicit experiments. Closed/wound/positive-volume and Euler checks reject known bad candidates, but Euler equality alone cannot certify that every opening or feature survives. Vertex-to-opposing-surface measurements are sampled, not global certified surface bounds. No edit history or smooth NURBS are created: **faceted STEP has one planar CAD face per retained triangle**. This is not a solution to Fusion's high-face-count editability problem.

Example using a local model you supply (geometry files are deliberately excluded from GitHub):

```bash
uv run --extra gui --extra topology fastcad organic-preflight model.stl \
  --units mm --faces 6000 --max-deviation 0.3 --preview out/candidate.vtp
uv run --extra gui --extra topology fastcad organic model.stl \
  --units mm --max-faces 6000 --max-deviation 0.3 \
  --output out/model.step --report out/model.report.json
```

Measured local preflights at 6,000 faces / 0.3 mm (millimetre units assumed for these tests): aloe **0.161 mm**, dinosaur with MeshLab **0.243 mm**, tree stump **0.114 mm**, and tusk **0.011 mm** pass the mesh checks. Repaired deer with MeshLab remains closed at **6,000** faces but measures **1.085 mm**, so the 0.3 mm request fails; a **1.1 mm** request produced a valid STEP with 6,000 faceted faces in ~31.5 s. The garden skull has odd Euler characteristic and is rejected as a suspected nonmanifold-vertex source pending further audit. The 730-face audio holder needs no reduction and is better suited to the mechanical workflow. None of these numbers guarantees the same outcome for other meshes or other units.

For **tested GUI settings and actual STEP export results for each local STL**, see [MODEL_SETTINGS.md](MODEL_SETTINGS.md).

**Experimental print check and primitive attempt:** choose **Organic print check · try sphere** in the GUI to set the layer height, print axis (normal to the intended layers), maximum sampled 2D outline difference, and optional cutoff for isolated islands narrower than a specified width in **both** planar directions. Set the cutoff to zero to keep all islands; a nonzero cutoff can hide small intentional details. The existing 3D deviation limit still applies. At most 64 evenly selected layer midplanes are compared using sampled contour points; this is **not** a real slicer, guaranteed print equivalence, or a certified error bound. The primitive attempt currently promotes **only a whole closed, near-spherical mesh** to one genuine spherical CAD face. There is no mixed sphere/organic-patch stitching or primitive fit on the skull. The output report lists `primitives_used` (`[]` for the skull) and the print-check measurements. Print-aware checking usually **adds** time and may require more faces.

```bash
uv run --extra gui fastcad organic model.stl --units mm --try-primitives \
  --max-deviation 0.3 --layer-height 0.2 --print-axis z \
  --xy-tolerance 0.5 --min-print-island 0.4 \
  --output out/model.print.step --report out/model.print.report.json
```

Historical cow-skull results in [FINAL_REPORT.md](FINAL_REPORT.md) refer to a source **no longer present** in this directory and must not be confused with the deer measurements above. Cow-skull geometry and its derivative screenshot are excluded from GitHub because their redistribution terms prohibit publication. A 5 mm-radius synthetic icosphere did qualify for a one-face OCCT spherical STEP (~0.65 s). Print-section checks are examples, not a guarantee of print equivalence; inspect actual slicer output and critical dimensions.

**Display support:** offscreen GUI controller tests pass. A real WSL2 Wayland/software-rendered GUI session also displayed both a blue source box and the orange reimported STEP box; the captured image below was inspected. VTK emits nonfatal framebuffer warnings. Qt X11 cannot launch on this host because system xcb libraries are missing. If Wayland rendering fails on your WSL setup, try `QT_QPA_PLATFORM=wayland LIBGL_ALWAYS_SOFTWARE=1 GALLIUM_DRIVER=llvmpipe uv run fastcad-gui`.

![Verified source-versus-STEP desktop comparison](docs/images/gui-planar-comparison.png)

## Usage

STL files have no units. Supply them explicitly. The planar reconstruction assumption must also be explicit:

```bash
uv run fastcad inspect model.stl --units mm
uv run fastcad segment model.stl --units mm --artifacts out/segments
uv run fastcad reconstruct model.stl --units mm --model-family polyhedral \
  --max-deviation 0.01 --output out/model.step --report out/result.json
uv run fastcad validate out/model.step --reference model.stl --units mm
uv run pytest
```

For a CAD-exported cylinder or supported single through-hole plate, explicitly opt into interpreting tessellation as curvature:

```bash
uv run fastcad reconstruct round.stl --units mm --model-family analytic \
  --intent cad-origin --max-deviation 0.02 --output round.step \
  --recipe-out round.recipe.json
uv run fastcad replay round.recipe.json --radius 4.4 --output edited.step
```

A polygonal prism and a tessellated cylinder may be indistinguishable in STL. The explicit intent is an assumption, not proof of the original model. Recipe replay edits only the two supported operation histories (`native_cylinder` or `extrude_profile → subtract_through_cylinder`). Editing the radius no longer compares the output to the original STL; validate it against an appropriate edited reference when available. A STEP file alone does not preserve the JSON recipe.

The CLI prints JSON and exits nonzero on unsupported topology or a failed build. Invalid/non-watertight meshes are not silently capped. An output STEP represents a boundary solid, **not** a parametric feature tree. See [PROGRESS.md](PROGRESS.md) and [FINAL_REPORT.md](FINAL_REPORT.md) for limitations and measured tests.

`inspect` checks mesh topology without constructing a CAD solid; `segment` also writes a compressed, readable NumPy array archive when given `--artifacts`. `validate` imports a STEP file and can compare it to an STL reference (`--reference part.stl --units mm`). A failed reconstruction does not publish a new STEP file. Existing files at the requested output path are **not** removed automatically.

## Architecture

```text
STL → explicit units → vertex indexing → adjacency and winding → globally checked planar regions
    → oriented shared boundary loops → analytical planar faces → sewed shells → solids
    → kernel checks → STEP write and reimport → machine-readable report
```

Only closed, manifold, explicitly declared supported geometry families are eligible. The analytical route fits and builds a complete round cylinder, or extrudes a single planar profile and subtracts one axial cylindrical through-bore; it rejects other families rather than falling back to triangle faces.

## What is measured

The report contains raw triangle count, planar-region/analytical-face count, solid count, face reduction, OCCT B-rep validity, volume difference, processing time, process peak resident memory and two directional sampled proximity distances. Sampled distances include original mesh vertices, triangle centroids and edge midpoints, measured against a tessellation of the reconstructed CAD. They are **not** a mathematical maximum-deviation bound. Because STL stores triangles rather than analytical surfaces, mesh-to-CAD deviation and deviation from original CAD can be different.

| Fixture | Mesh triangles | STEP faces | Solids | Result |
|---|---:|---:|---:|---|
| Dense 20 × 11 × 7 mm box | 768 | 6 | 1 | Reimported analytical planes; 1540 mm³ |
| Concave L prism | 20 | 8 | 1 | Reconstructed concave planes; 700 mm³ |
| Box with polygonal through-hole | 32 | 10 | 1 | Interior wires preserved; 1140 mm³ |
| Ø8 × 12 mm cylinder | 512 | 3 | 1 | One genuine cylindrical face; sampled mesh deviation ~0.0012 mm |
| 20 × 15 × 4 mm plate, Ø8 bore | 1024 | 7 | 1 | Genuine cylindrical bore wall; sampled mesh deviation ~0.00050 mm |

Measured fresh-process runtime on a Linux x86-64 WSL2 environment is 0.105 s median for a 768-triangle box (five trials), 1.36 s for 12,288 facets, and 5.26 s for 49,152 facets (one trial each). These runs have reported peak RSS of ~385 MiB, ~527 MiB and ~968 MiB. Reproduce using `uv run python benchmarks/run.py --subdivisions 3 --repeat 5`. Full records are in `benchmarks/results-*.json`.

New measured three-run medians: 512-triangle cylinder **1.10 s** (~559 MiB peak RSS), 1024-triangle bore plate **1.09 s** (~543 MiB peak RSS). Reproduce with `uv run python benchmarks/run.py --family cylinder --repeat 3` or `--family bore --repeat 3`.

## Known limitations

- This is a **partial implementation** of [PLAN.md](PLAN.md). Mixed organic primitive/freeform reconstruction, local primitive regions on the skull, blind holes, chamfers, fillets, general feature histories and FreeCAD native document export are not available. Only a full-body sphere can be promoted to an organic primitive. A small radius-editable recipe subset works; the GUI lacks the full planned interactive feature inspector and quantified responsiveness test.
- The `polyhedral` declaration is an **assumption**: a cylinder STL treated as a polygonal prism is not evidence that a compact cylinder was recovered. Choose analytical CAD-origin interpretation only when appropriate.
- Self-intersections, T-junctions and overlapping independent shells are not completely audited. Nested shells are rejected in tested cases, not built as cavity solids.
- Floating-point source precision, stored OCCT tolerances and a certified global surface-deviation bound need further work. Current accuracy checks are sampled, and the 100k-triangle performance gate has not been tested.
- Distribution of a binary bundle requires a further audit of OCCT and transitive native dependencies. Python source code is Apache-2.0 licensed.

## Development

```bash
uv run pytest -q
QT_QPA_PLATFORM=offscreen PYVISTA_OFF_SCREEN=true uv run --extra gui pytest -q
uv run ruff check src tests benchmarks
uv run mypy src/fastcad --ignore-missing-imports --follow-imports=skip
```

The OCP Python binding is treated as untyped by mypy. Exact dependency versions are in `uv.lock`. For complete status, test outcomes and remaining acceptance criteria, read [FINAL_REPORT.md](FINAL_REPORT.md) and [PROGRESS.md](PROGRESS.md).
