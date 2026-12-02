# Automated STL-to-Parametric CAD Reconstruction — Implementation Plan

**Assessment date:** 2026-12-01  
**Project directory:** `/home/jadwin/fast_CAD_reconstructor`  
**State at assessment:** empty directory; no implementation or benchmarks exist.  
**Document purpose:** self-contained specification and execution handoff. This is a plan, not a claim of demonstrated reconstruction performance.

## 1. Executive decision and feasibility

Build a deterministic, mesh-topology-aware reconstruction engine in Python, with NumPy/SciPy for recognition and Open CASCADE (OCCT) through OCP for CAD construction. Begin with a CLI and planar polyhedral solids. Add analytical cylinders before attempting native feature histories. Keep numerical geometry, topology reconciliation, kernel operations, and presentation separate.

The defining success criterion is **compact, accurate, practically editable CAD**, not merely successful STEP serialization.

### 1.1 Feasibility by capability

| Capability | Assessment | Conditions and principal difficulty |
|---|---|---|
| Connected coplanar merging | High feasibility | Clean CAD-exported meshes; validate whole regions, preserve shared boundaries and holes |
| Planar closed B-rep | High feasibility within MVP contract | Global shared-edge construction is essential; sewing independently projected polygons is insufficient |
| Cylinders and circular boundaries | High/moderate | Sufficient angular coverage and good tessellation; partial arcs can be ill-conditioned |
| Cones and spheres | Moderate | Fitting is tractable; trimming, singularities, and competition with simpler models complicate reconstruction |
| Straight, constant-radius plane-plane fillets | Moderate | Supports, tangencies, radius, finite extent, and end geometry must all be identifiable |
| Native fillet replay | Moderate on constrained fixtures | Recovering the finite pre-fillet solid and selecting the correct edge are harder than estimating radius |
| Holes/bosses/extrusions/pockets | Moderate on restricted mechanical families | Surface signatures alone do not determine material side or original operation order |
| General interacting fillets/freeform reconstruction | Research-scale | Missing supports, vertex blends, ambiguous topology, and kernel limitations |
| Original feature history recovery | Not generally identifiable | Produce an equivalent, documented inferred history, not a claim of recovering the author's original history |

An STL contains sampled boundary geometry without units, exact curvature, feature identity, or construction history. An intentional regular polygon and a tessellated circle can produce identical input. No deterministic or learned method can resolve every such case from that input alone. Support competing hypotheses, explicit assumptions, and abstention.

### 1.2 Output levels — keep these distinct everywhere

1. **Analysis:** validated mesh, segmentation, candidates, diagnostics; no solid implied.
2. **Boundary reconstruction:** compact analytical B-rep, editable using direct CAD modeling; no feature history implied.
3. **Feature reconstruction:** replayable inferred operation graph with named parameters and provenance.
4. **Native parametric document:** supported operations exported as real native features, tested by editing and regeneration.

STEP exports level 2 geometry. Standard STEP exchange through the chosen stack does not preserve a general executable feature tree. A JSON recipe or CadQuery script is a separate deliverable; a FreeCAD document with only an imported `Part::Feature` is not level 4.

### 1.3 Operating policy

- Default input domain: clean, CAD-origin mechanical meshes, not noisy scans.
- Every input triangle receives an accounted-for disposition: region, unsupported, ambiguous, or explicitly recorded preprocessing removal. Report area as well as counts.
- No silent hole filling, decimation, coordinate snapping to preferred dimensions, freeform approximation, or triangle-face fallback.
- A failed solid attempt still emits diagnostics and inspectable intermediate artifacts. Diagnostic geometry is labeled as such.
- Numerical recognition is deterministic for fixed input, configuration, dependency versions, and execution settings. Do not promise byte-identical STEP across kernels/platforms.
- Explicit approximation may be allowed within user budgets; it remains labeled inferred/approximate.

## 2. Existing solutions, research, and reuse decision

The sources below were inspected as documentation/metadata on the assessment date. Their published benchmarks were **not independently reproduced**. Public repository descriptions can change and sometimes contradict their own changelogs; pin commits and inspect actual code/tests before reuse.

### 2.1 Relevant projects

| Project | Evidence and relevance | Reuse decision and limitation |
|---|---|---|
| **FreeCAD / OCCT** | Mature B-rep modeling, STEP, sketches and native feature documents. Conventional mesh-to-shape/refine workflows primarily merge facets. | Use OCCT as kernel. Use FreeCAD later as an optional document exporter, in a separate process. Mesh-to-shape is a comparison baseline, not the architecture. |
| **Analysis Situs** [S1] | Documents mesh facets → B-rep faces → planar face maximization; reverse-engineering topology tools provide useful precedents. | Study topology/diagnostics. The documented direct conversion cannot recover curvature. Check licensing of each specific open-source/commercial module before copying; no dependency proposed. |
| **BlinkingSun/stl2step** [S2] | C++/OCCT CLI/library; coplanar merging, analytical recovery, multiple bodies and structured output. README describes a faceted fallback and explicitly discusses polygon/curve and chamfer/fillet classification limitations. Source LICENSE is MIT; OCCT is separate. | External benchmark candidate and source-level reference. Do not wrap it as the primary engine: its fallback and ambiguity policies differ. README mixes a “premium” label with MIT source licensing and differing capability lists; audit pinned source and shipped binaries separately. |
| **David-Feldt/breptile** [S3] | Python/OCP/build123d pipeline, region growing, primitive fitting, shared circular rims, UV coverage checks, STEP reporting. MIT. | Strong reference for trim/seam handling; evaluate narrowly reusable helpers/tests after audit. Its faceted fallback, optional decimation/repair and vertex-only fit guarantee do not satisfy this project's default policy. |
| **MasoudMiM/MeshToFeatures** [S4] | FreeCAD workbench with a FreeCAD-independent numerical core, feature planning and native PartDesign execution. LGPL-2.1-or-later stated. | Strong architectural/native export precedent. Its dimensional snapping, correction pass and skipped-feature behavior require different policies here. Copying code retains LGPL obligations; do not relicense it as permissive project code. |
| **Point2STEP / Point2CAD** [S5] | Segmented point cloud fitting, surface intersections, candidate topology, and (Point2STEP) integer programming for topology consistency. Includes learned/freeform components. | Research reference, not runtime dependency. Point2STEP assumes input segmentation and reports kernel-valid output on only a subset, illustrating that good fitting does not solve topology. Verify component licenses before any reuse. |
| **CGAL Shape Detection** [S6] | Deterministic region growing and Efficient RANSAC; planes/cylinders/spheres and other primitive methods. | Use published mathematics as reference. Avoid a mandatory C++ dependency initially. Shape Detection is GPL-licensed, not covered by a blanket claim that all CGAL is LGPL; commercial licensing is another option. |
| **CNCKitchen/meshStep** [S7] | Despite its name, it converts STEP **to mesh**, with shared-boundary tessellation and face provenance. AGPL-3.0-only stated. | Not an STL reconstruction engine. Possible independently licensed benchmark-data generator later; not bundled. Useful reminder that CAD tessellation itself can introduce topology defects. |

**Build-versus-reuse decision:** retain control over the recognition, error policy and shared-topology IR; use established libraries for mesh I/O, numerical optimization, polygon predicates, proximity queries and kernel modeling. Before implementing complex trim logic, run a bounded reuse evaluation of stl2step and breptile on the project's own fixtures. Adopt a helper only if its license, provenance, determinism, error handling and invariant tests fit; otherwise implement the published method independently. Avoid maintaining a fork of an entire conversion application.

### 2.2 Research foundations

- Várady, Martin and Cox, **Reverse engineering of geometric models—an introduction** (1997), DOI `10.1016/S0010-4485(96)00054-1`: foundational separation of segmentation, fitting and reconstruction.
- Schnabel, Wahl and Klein, **Efficient RANSAC for Point-Cloud Shape Detection** (2007), DOI `10.1111/j.1467-8659.2007.01016.x` [S8]: primitive hypotheses, normal constraints and connected support. Useful later for outliers; randomized RANSAC is not the default deterministic method.
- CGAL's region-growing documentation [S6]: whole-region distance/normal gates, seed ordering and polygon-mesh neighborhoods. Implement mesh-aware deterministic growth rather than point-cloud-only clustering.
- Fayolle and Friedrich, **A Survey of Methods for Converting Unstructured Data to CSG Models** (2023) [S9]: fitting primitives and recovering a constructive program are separate problems; restrict the operation vocabulary before searching histories.
- Point2STEP [S5]: topology consistency and kernel validity require independent checks even with supplied segmentation. Its reported results are on a different input/task and must not be treated as comparable application benchmarks.
- Standard numerical methods: weighted orthogonal least-squares/PCA, geometric least-squares circle/cylinder fitting, robust losses and constrained least squares. Algebraic fits provide initial values, not final geometric residuals.

### 2.3 Source register

- [S1] https://analysissitus.org/features/features_re-direct-mesh-to-brep.html and https://analysissitus.org/features/features_re-define-topology.html
- [S2] https://github.com/BlinkingSun/stl2step and https://raw.githubusercontent.com/BlinkingSun/stl2step/main/LICENSE
- [S3] https://github.com/David-Feldt/breptile
- [S4] https://github.com/MasoudMiM/MeshToFeatures
- [S5] https://github.com/lukau2357/point2step and https://github.com/prs-eth/point2cad
- [S6] https://doc.cgal.org/latest/Shape_detection/index.html and https://doc.cgal.org/latest/Shape_detection/group__PkgShapeDetectionRef.html
- [S7] https://github.com/CNCKitchen/meshStep
- [S8] https://cg.cs.uni-bonn.de/publications/schnabel-2007-efficient
- [S9] https://arxiv.org/abs/2305.01220
- [S10] https://github.com/CadQuery/OCP and https://github.com/CadQuery/ocp-build-system
- [S11] https://pypi.org/pypi/cadquery/json and https://pypi.org/pypi/cadquery-ocp/json
- [S12] https://dev.opencascade.org/doc/occt-7.9.0/overview/html/occt_user_guides__modeling_algos.html
- [S13] https://dev.opencascade.org/doc/occt-7.8.0/refman/html/classBRepFilletAPI__MakeFillet.html
- [S14] https://dev.opencascade.org/resources/licensing

Execution task T01 must record exact revisions and license files for any adopted third-party code or benchmark assets. These are references, not instructions to adopt all dependencies.

## 3. Recommended stack, dependencies and licensing

### 3.1 Baseline

| Layer | Choice | Rationale / boundaries |
|---|---|---|
| Language | Python 3.12 initially | Broad scientific/native wheel compatibility; type hints and array-based algorithms |
| Numeric arrays | NumPy, float64 | Vectorized triangle geometry, moments and residuals; no per-triangle Python objects |
| Optimization/spatial | SciPy | SVD/eigensolvers, `least_squares`, sparse graphs, spatial indexing |
| Mesh I/O and queries | Trimesh, explicit `process=False` | Convenient STL and diagnostics; preprocessing remains controlled and recorded |
| Planar predicates | Shapely 2.x | Loop containment and simplicity validation; avoid polygon union as the primary boundary extractor |
| Proximity acceleration | Trimesh proximity with explicit `rtree` dependency where required | Verify runtime dependencies; benchmark before replacing with a custom BVH |
| CAD kernel binding | OCP, compatible 7.9.x baseline | Direct control over surfaces, shared edges, pcurves, shells, tolerances and STEP |
| High-level CAD | CadQuery 2.8.0, optional/test extra | Fixture generation and later operation/script export; not core topology authority |
| GUI | PySide6 + PyVista + pyvistaqt/VTK, Phase 4 | Desktop interaction, cell labels/picking and synchronized views |
| CLI | Standard-library argparse | Small dependency surface; subcommands and JSON report are sufficient |
| Tests | Pytest; Hypothesis optional dev extra | Geometry invariants, fixtures, metamorphic tests, integration and regressions |
| Packaging | pyproject.toml + uv lock | Reproducible resolution and pinned CI environment; normal pip installation supported |
| Quality | Ruff, mypy, structured standard logging | Typed contracts; numerical and kernel errors get stable diagnostic codes |

**Important compatibility finding:** inspected PyPI metadata reports CadQuery 2.8.0 requires `cadquery-ocp>=7.9.3.1,<8.0`. The latest OCP metadata reports 8.0.1.1.0 and VTK 9.6.2; its build documentation also lists API changes. Therefore, select and lock the compatible OCP 7.9.x wheel with CadQuery 2.8.0 on Python 3.12 in T01. Do not independently upgrade OCP to 8.x. Exact resolved numerical/GUI pins belong in the tested lockfile, not guessed here.

The newer OCP no-VTK wheel could reduce CLI install size, but upstream documents a different test matrix. Do not install full/no-VTK packages into one environment. Evaluate that variant only after core compatibility tests, without making it an MVP prerequisite. Decoupled/headless CLI means no display requirement, not necessarily zero VTK installation footprint.

Primary support: Linux x86-64. Add Windows x86-64 and macOS arm64 smoke/release jobs after wheel verification. Do not imply that a pure Python project eliminates native library/ABI constraints.

### 3.2 License policy

Recommend **Apache-2.0 for original project code**, with third-party notices. Owner may choose MIT before the first release; this does not alter dependency obligations.

| Dependency/component | Expected upstream license family | Distribution consideration |
|---|---|---|
| Python | PSF | Include relevant runtime notices if bundled |
| NumPy / SciPy | BSD-style; wheels contain additional components | Inspect wheel notices, BLAS and bundled runtimes |
| Trimesh / PyVista / pyvistaqt | MIT | Retain attribution; verify pinned versions |
| Shapely / GEOS | BSD / LGPL respectively | Binding and bundled geometry engine have different licenses |
| rtree / libspatialindex | MIT / MIT (verify binaries) | Record native dependency in manifest |
| OCP / CadQuery | Apache-2.0 | OCP license does not replace OCCT license |
| OCCT | LGPL-2.1 with additional exception | Distribute notices and applicable source/relinking materials under actual packaging arrangement |
| VTK | BSD-style | Audit bundled third-party notices |
| PySide6 / Qt | LGPLv3/GPL/commercial, module dependent | Use LGPL-available modules and satisfy redistribution obligations; audit desktop bundle |
| Pytest | MIT | Development dependency |
| FreeCAD export runtime | LGPL-based application with component licenses | Separate-process optional integration; inspect distributed bundle before shipping it |

Do not copy GPL/AGPL code into an Apache-only implementation without changing the applicable distribution strategy. An optional subprocess is not a blanket legal exemption. Source visibility, binary availability and open-source licensing are separate questions. Synthetic fixtures generated by this project are the default redistributable corpus; third-party model licenses must be recorded individually.

## 4. Scope and product behavior

### 4.1 Phase 1 MVP

Supported: ASCII/binary STL; user-specified units; finite, orientable, manifold planar polyhedra; concave planar faces; polygonal holes/tunnels; disconnected solids; rotated geometry; exact duplicate STL vertices; consistent repair of winding; bounded planar numerical deviations.

Nested shells that form enclosed cavities are analyzed and explicitly rejected in Phase 1 unless shell-containment assembly is implemented and passes its separate tests. A through-hole is supported and does not require a separate inner shell.

Outputs: JSON report, versioned intermediate artifacts, compact planar B-rep, validated STEP, CLI, generated tests and benchmark runner. A rectangular prism must have six faces regardless of triangulation density.

No curved recognition guarantee, GUI, history inference, native parametric document, general mesh repair, or automatic faceted fallback in MVP. Input that appears to contain curved tessellation is marked unsupported/ambiguous rather than advertised as analytical reconstruction.

**Polyhedral versus faceted distinction:** all STL triangles are planar, so plane segmentation alone cannot establish that a mesh was intended as a polyhedron. Phase 1 requires an explicit `--model-family polyhedral` declaration for reconstruction. The report calls the result a planar boundary reconstruction under that assumption. Analysis may flag smoothly rotating normal bands. No minimum triangle-count rule may discard legitimate small planar faces. A separate explicit triangle-face fallback, if later implemented, is always labeled and excluded from successful compact-reconstruction metrics.

### 4.2 Later scopes

- Phase 2: planes/cylinders and line/circle trims; through/blind holes and cylindrical bosses; restricted planar-cylinder junctions first. Cones/spheres get a gated extension, not a hidden MVP obligation.
- Phase 3: chamfers, isolated constant-radius plane-plane straight-edge fillets, sharp-body recovery, native feature replay, simple extrusion/pocket plans and dependency handling.
- Phase 4: visual inspection, decisions/overrides, tolerance reruns, comparison and export.
- Phase 5: editable graph, regeneration, supported CadQuery scripts and FreeCAD native documents.
- Deferred research: intersecting bores with general intersection curves, interacting fillets, spherical corner patches, curved-edge blends/tori, variable radii, noisy scans, general NURBS, arbitrary CSG/history search, design-intent snapping, patterns, assemblies with mating constraints and GPU acceleration.

Cones, spheres, counterbores and countersinks are not forgotten: explicit extension tasks appear after the cylinder core. Arbitrary oblique cylinder-plane cuts require ellipses, not circular fits, and remain unsupported until the corresponding trim implementation exists.

## 5. Architecture and repository layout

```mermaid
flowchart TD
    CLI[CLI] --> RUN[Pipeline runner]
    GUI[Desktop controller] --> RUN
    RUN --> ING[1 Mesh ingestion]
    ING --> PRE[2 Validation and preprocessing]
    PRE --> TOP[3 Mesh topology]
    TOP --> SEG[4 Surface segmentation]
    SEG --> FIT[5 Primitive fitting and reassignment]
    FIT --> FEAT[6 Feature candidates]
    FEAT --> PLAN[7 Dependencies and reconstruction plan]
    PLAN --> REC[Shared vertices / curves / trims]
    REC --> BREP[8 B-rep construction]
    BREP --> OPS[9 Native operations if justified]
    OPS --> VAL[10 Geometry and topology validation]
    VAL --> EXP[11 STEP / recipe / native export]
    FIT --> REC
    RUN <--> STORE[Versioned artifacts / diagnostics / progress]
    STORE --> GUI
```

The default surface route passes a no-op feature plan. Feature execution may instead build a pre-feature body and apply operations; validate against the reconstructed boundary target and original mesh. Mixed routes are allowed only with an explicit per-region provenance map.

```text
fast_CAD_reconstructor/
  pyproject.toml
  uv.lock
  README.md
  LICENSE
  THIRD_PARTY_NOTICES.md
  src/fastcad/
    __init__.py
    cli.py
    config.py
    pipeline.py
    contracts.py              # small typed IR; split only as it grows
    artifacts.py
    diagnostics.py
    mesh/
      io.py
      preprocess.py
      topology.py
      validation.py
    geometry/
      frames.py
      tolerances.py
      residuals.py
      predicates.py
    segmentation/
      planar.py
      curved.py
      boundaries.py
    fitting/
      plane.py
      circle.py
      cylinder.py
      cone.py                 # later
      sphere.py               # later
      selection.py
    features/
      registry.py
      holes.py
      extrusions.py
      chamfers.py
      fillets.py
      planning.py
    reconstruction/
      topology.py             # global shared curve/vertex reconciliation
      constraints.py
    kernel/
      adapter.py
      ocp_backend.py
      builders.py
      healing.py
      operations.py
      queries.py
    validation/
      topology.py
      deviation.py
      metrics.py
    export/
      step.py
      recipe.py
      cadquery_script.py      # later
      freecad_document.py     # later, subprocess bridge
    gui/                      # Phase 4 only; no backend imports from here
  tests/
    unit/
    integration/
    regression/
    fixtures/
      generators.py
      manifests/
      tiny_stl/
  benchmarks/
    generate.py
    run.py
    compare.py
    manifest.json
    results/README.md
  examples/
  docs/
    architecture.md
    algorithms.md
    tolerances.md
    limitations.md
    formats.md
    compatibility.md
  .github/workflows/
```

Create modules when the relevant task is implemented; do not create empty frameworks for every future primitive. The feature registry is a simple ordered list of recognizers, not a plugin-discovery framework. Array CSR adjacency is preferred over NetworkX for triangle-scale graphs; feature-level graphs can use small dictionaries and topological sort.

## 6. Core data structures and interface contracts

Use frozen dataclasses for metadata, read-only contiguous arrays for geometry, and explicit schema versions for persistence. OCP objects stay behind the kernel boundary. All dimensions in the public IR are millimetres; angles are radians. Numerical fitting may use normalized coordinates only with an explicit reversible transform.

### 6.1 Required records

| Record | Required fields / invariant |
|---|---|
| `SourceInfo` | File hash, source path, format, declared/assumed units, scale-to-mm, source coordinate precision, import version |
| `MeshData` | `vertices_mm: float64[N,3]`, `triangles: int64[M,3]`, normals/areas, source triangle IDs, source-to-processed mapping, component IDs; nonfinite values forbidden |
| `PreprocessReport` | Removed/merged/reoriented entities, reasons, displacements, before/after topology metrics; original mesh retained |
| `MeshTopology` | Unique undirected edges `[E,2]`; CSR edge→halfedges incidence; halfedge origin/destination/face/next/twin; CSR face neighbors; boundary/nonmanifold IDs |
| `TolerancePolicy` | Explicit values, units, derivation method, numeric floor, global error budget and repair cap |
| `Plane` | Unit normal `n`, offset `d` with `n·x=d`, local frame; deterministic sign plus independent face orientation |
| `Cylinder` | Unit axis `a`, axis point `c` in documented gauge, radius `r>0`; support interval and angular domain belong to region, not infinite surface |
| `Cone` | Apex, unit axis, half-angle `(0,pi/2)`, selected nappe |
| `Sphere` | Center and positive radius |
| `CurveModel` | Tagged line/circle/ellipse/intersection curve; parameter range, geometry parameters, source chain IDs |
| `SurfaceCandidate` | ID, primitive, region IDs, source support, residuals, condition number, coverage, alternatives, evidence flags, rejection reasons |
| `Region` | Connected triangle IDs, status, candidate IDs, oriented boundary halfedges, neighboring region IDs; no triangle silently unassigned |
| `BoundaryLoop` | Ordered directed edge uses, frame/UV path, parent loop, nesting depth, role, residual; simple and closed or explicitly invalid |
| `FitReport` | Max/RMS vertex and sampled-surface residuals separately; angular residuals; coverage; parameter sensitivity; hard-gate results; normalized heuristic score |
| `TopologyIR` | Global vertices, shared curves, edge uses with orientation, per-face pcurves/trims, shells and body grouping; shared entity identity explicit |
| `FeatureCandidate` | Kind, parameters, evidence regions, supports, material side, consumed/produced geometry, competing candidates, status and dimensional uncertainty |
| `OperationNode` | Stable ID, kind, inputs, parameters, semantic selectors, dependencies, preconditions, output mapping, validation result |
| `ReconstructionPlan` | Surface/feature/hybrid route, ordered DAG, unresolved conflicts, reconstruction level, source ownership map |
| `KernelShapeRef` | Opaque adapter handle; in-process only; serialized shape is a versioned BREP artifact, not a Python pickle |
| `ValidationReport` | Validity, closure, orientation, material components, distances, confidence of estimates, volume/area, dimensional errors, kernel tolerances |
| `RunReport` | Status, stage timings, peak RSS, coverage, units, all configs/versions/seeds, artifact paths, diagnostics, output level |

Status values: `accepted`, `rejected`, `ambiguous`, `unsupported`, `failed`; run status: `success`, `partial`, `failed`, `cancelled`. `partial` cannot be promoted to a complete validated solid because a file was written.

### 6.2 Interface sketch

```python
from dataclasses import dataclass
from pathlib import Path
from typing import Generic, Protocol, TypeVar

T = TypeVar("T")

@dataclass(frozen=True)
class StageResult(Generic[T]):
    value: T | None
    status: str                 # implement as enums
    diagnostics: tuple["Diagnostic", ...]
    artifact_ids: tuple[str, ...]
    elapsed_s: float

class ProgressSink(Protocol):
    def emit(self, event: "ProgressEvent") -> None: ...

class CancellationToken(Protocol):
    def is_cancelled(self) -> bool: ...

class FeatureRecognizer(Protocol):
    name: str
    def detect(self, model: "RecognizedModel",
               config: "RecognitionConfig") -> tuple["FeatureCandidate", ...]: ...

class CadBackend(Protocol):
    def build(self, topology: "TopologyIR",
              policy: "TolerancePolicy") -> StageResult["KernelShapeRef"]: ...
    def apply(self, shape: "KernelShapeRef", operation: "OperationNode",
              policy: "TolerancePolicy") -> StageResult["KernelShapeRef"]: ...
    def validate(self, shape: "KernelShapeRef") -> "KernelValidation": ...
    def export_step(self, shape: "KernelShapeRef", path: Path,
                    options: "StepOptions") -> StageResult[Path]: ...

def load_mesh(path: Path, config: "ImportConfig") -> StageResult["MeshData"]: ...
def preprocess(mesh: "MeshData", policy: "TolerancePolicy") -> StageResult["PreparedMesh"]: ...
def build_adjacency(mesh: "MeshData") -> StageResult["MeshTopology"]: ...
def segment(mesh: "PreparedMesh", config: "SegmentationConfig") -> StageResult["Segmentation"]: ...
def fit_surfaces(seg: "Segmentation", config: "FitConfig") -> StageResult["RecognizedModel"]: ...
def plan_reconstruction(model: "RecognizedModel", decisions: "Decisions") -> StageResult["ReconstructionPlan"]: ...
def reconcile_topology(plan: "ReconstructionPlan") -> StageResult["TopologyIR"]: ...
def validate_geometry(shape: "KernelShapeRef", source: "PreparedMesh",
                      config: "ValidationConfig") -> StageResult["ValidationReport"]: ...
```

Define each forward-referenced record in the task that introduces its producer. Stage consumers reject incompatible schema/config hashes and missing mandatory invariants. Expected geometry failures return diagnostics; programming errors retain tracebacks and produce an internal-error status.

### 6.3 Artifacts and identities

- JSON for metadata, parameter values and manifests; NPZ for arrays, loaded with `allow_pickle=False`; optional VTP/PLY for visualization; BREP for kernel checkpoints.
- Cache key: source hash + canonical configuration + stage version + upstream artifact hashes + relevant dependency versions.
- IDs stable within a run and replay of the same canonical input. Triangle permutation tests compare geometry/support equivalence, not raw index IDs.
- Preserve original triangle IDs through preprocessing. Many-to-one mappings use CSR arrays.
- Kernel operation history (`Generated`, `Modified`, `IsDeleted`, where available) plus semantic signatures map faces/edges through operations. Never persist “Edge17” as the sole identity.
- Separate user decisions from derived artifacts: accept/reject candidate, assert intended polygon/curve, override radius/units, lock a parameter. Recompute affected descendants.

## 7. Numerical policy

### 7.1 Coordinates and precision

Read STL values into float64, but retain that binary STL coordinates generally started as float32. Converting to float64 cannot restore lost precision. Estimate source ULP at original coordinate magnitudes before centering. Large world offsets can destroy small features before import.

Convert explicit input units to mm, center for numerical work, and divide by bounding-box diagonal `D` for fit conditioning. Reject `D=0`. Apply inverse transforms exactly once on return. Build OCCT geometry in a centered mm frame initially; restore placement for export and validate the placement round trip. For extreme physical scales, either use a tested similarity-scaled kernel workspace with scaled tolerances or return an explicit scale-range failure.

### 7.2 Separate tolerances

Never use a single epsilon for every stage. Initial **starting values for clean CAD STL**, subject to fixture calibration:

| Parameter | Initial policy |
|---|---|
| `max_deviation_mm = E` | User-specified; CLI may offer an explicit 0.01 mm preset after units are chosen |
| `fit_distance_mm` | At most `E/4`; defines vertex-to-primitive residual budget |
| `boundary_distance_mm` | At most `E/4` |
| `repair_displacement_mm` | At most `E/10`, default geometry-moving repairs disabled |
| `weld_distance_mm` | 0 for exact duplicates; positive weld opt-in, at most `E/10` |
| `plane_angle_rad` | 0.1 degree converted to radians as a starting gate |
| `curve_normal_angle_rad` | Separate tessellation-aware gate, initial 5 degrees plus explicit local discretization allowance |
| `kernel_tolerance_mm` | At least measured OCCT operational floor; target no more than `E/20` |
| `sew_tolerance_mm` | Starts at kernel tolerance; bounded by repair/boundary budgets, never unbounded retry |
| `validation_resolution_mm` | Target at most `E/10` for adaptive verification |

These stage budgets are not a proof that errors add linearly across nonlinear modeling operations. Record cumulative displacements and **always validate final geometry against the unchanged input**. A kernel entity's tolerance is an uncertainty allowance, not proof of displacement or accuracy; inspect both actual gaps and stored tolerances.

Compute a numerical floor from float64 operations, source quantization and observed coordinate scale. If requested fidelity is below usable source precision or kernel capability, report it; do not silently inflate tolerances. Relative policies are useful for normalized benchmarks, but must be explicit and must not erase small features on large parts. No automatic rounding radii, making faces parallel, or declaring coaxiality merely because values look close.

### 7.3 Tessellation versus surface fidelity

Fit CAD-origin curves to vertices, which often lie on the original analytical surface. Triangle interiors lie on chords and do not. For a circular chord of length `l` and radius `r`, sagitta is

`s = r - sqrt(r*r - (l/2)^2)`.

Do not bias cylinder radius inward by fitting facet centroids as if they were samples of the original surface. Use centroids for normals and sampling weights, while retaining a separate tessellated-surface error. A coarse mesh may support a good radius estimate yet violate a strict mesh-to-CAD surface budget. Report that conflict and require an explicit larger budget; do not loosen it automatically. Estimated chord error is evidence, not known ground truth.

## 8. Stage-by-stage algorithms

### 8.1 Ingestion and preprocessing

1. Detect/read ASCII or binary STL robustly; never classify solely by a `solid` prefix. Reject truncated/nonfinite geometry with source IDs.
2. Preserve raw geometry and STL normals; recompute normals from vertices, using stored normals only as diagnostics.
3. For triangle `(p0,p1,p2)`, compute `q=(p1-p0)×(p2-p0)`, `A=||q||/2`, `n=q/||q||`, `d=n·p0`.
4. Exact duplicate vertices can be indexed without moving geometry. Positive-distance welding uses a spatial index and bounded cluster diameter, not transitive union-find that can merge a long chain. Reject merges that collapse real edges, join thin walls or create nonmanifold incidence.
5. Remove exact zero-area and duplicate facets only with provenance and topology revalidation. Near-degenerate/sliver triangles are reported and retained unless a configured, bounded repair proves safe. Oppositely oriented duplicate facets can represent a double sheet; do not silently erase evidence.
6. Propagate consistent winding over manifold shared edges. A contradiction means nonorientable/inconsistent topology. Choose outward orientation only after closed-shell/material containment analysis; signed volume alone is insufficient for nested shells.
7. Compute connected components, boundary edges, edge/vertex manifoldness and intersections. Use AABB broad phase and triangle-triangle predicates; exclude legitimate shared-edge contact but detect overlaps and intersections beyond shared entities.
8. No smoothing, remeshing, automatic caps or generic `repair()` call. Open/nonmanifold meshes remain analyzable but do not qualify for solid output.

### 8.2 Topology

Create three directed halfedges per triangle; sort canonical undirected endpoint pairs. Incidence 1 = boundary, 2 = candidate manifold edge, greater than 2 = nonmanifold. Verify opposite directions after winding repair. Vertex links must form a cycle for closed manifold vertices and a path for boundary vertices; edge incidence alone misses bow-tie vertices.

Detect T-junctions (a vertex in another edge's interior) using spatial candidates. Default: diagnose/reject for solid reconstruction. A later local splitting repair may be added with preserved coordinates and full revalidation. Never identify geometrically close but topologically distinct surfaces automatically.

### 8.3 Planar segmentation

Weighted orthogonal least squares: compute centroid `mu` and covariance `C=sum(w_i (p_i-mu)(p_i-mu)^T)`. The smallest-eigenvalue unit eigenvector is the fitted normal, `d=n·mu`. Use triangle-integrated moments or area-balanced vertex weights to avoid density bias; validate all original vertices independently of weights.

Seed deterministically by local planarity, then area, then canonical geometry key. Grow only through edge adjacency. Each addition must satisfy distance to a stable seed/provisional plane and normal compatibility. Refit in bounded batches, then revalidate the **entire** region against the new plane. Split rejected triangles into connected components; never drop them. Merge adjacent regions only if the union passes whole-region max distance and normal tests. Disconnected coplanar patches retain distinct region IDs, even if sharing a `Plane` model.

For performance, first grow against a frozen seed plane in linear work, then refit/validate, then merge. A correct but quadratic “refit all vertices for every added face” implementation may be used on tiny prototypes, not shipped as the only path.

Small normal differences cannot accumulate into a curved region mislabeled planar. A long gently bent strip is a required negative test. True single-triangle design faces remain legal.

### 8.4 Boundary loops and simplification

Boundary halfedges are those whose twin belongs to another region or is absent. Traverse using oriented halfedge topology, not nearest-neighbor endpoint sorting. At branching/pinched boundaries, either split a valid multi-loop face region using documented topology or return ambiguity; never select an arbitrary next edge.

Project into a deterministic orthonormal plane frame `(u,v,n)`. Test loop closure, simplicity, signed area and containment. Build a nesting tree with robust point-in-polygon predicates; largest-area loop alone is not a sufficient hole classifier. Every even-depth exterior owns immediate odd-depth holes; disconnected islands become separate faces. Orient outer/inner wires consistently with face orientation.

Remove a vertex only if its distance to the replacement segment is within boundary budget, ordering/shape are preserved, and it is not a shared junction or feature endpoint. Simplify shared chains **once globally**, then reuse their reversed edge sequence for the neighbor. No independent per-face Douglas–Peucker that opens seams or removes a thin hole.

### 8.5 Curved candidate generation and primitive fitting

Retain planar patch segmentation as evidence, then gather connected normal-varying bands and possible unions of narrow planar facets. A cylinder tessellation is itself many planar strips; “fit only unassigned triangles” misses it. Competing hypotheses may overlap during fitting, but final region ownership is exclusive.

Use mesh adjacency, normal statistics, boundary shape and curvature-scale evidence to seed candidates. Smooth dihedral thresholding is only a proposal mechanism. Fit each candidate globally, split at systematic residual changes, and compare primitive families.

**Cylinder:** solve the smallest eigenvector of `sum(A_f n_f n_f^T)` for axis direction `a` (ideal cylindrical facet normals are perpendicular to `a`). Check eigenvalue separation. Project vertices into a perpendicular 2D basis, initialize a circle, then minimize geometric residual

`e_i = ||(I-aa^T)(p_i-c)|| - r`, with `||a||=1`, `r>0` and gauge `a·(c-mu)=0`.

Refine axis with two tangent-plane parameters, center in two transverse coordinates and radius, using `scipy.optimize.least_squares`; use robust losses to propose fits but require final max-residual gates on all claimed support. Normals are a secondary constraint with tessellation-aware angular error, not exact radial vectors at every vertex. Validate axial extent, angular coverage, supported UV domain and radius stability across independent axial bands. A near-plane tiny arc is ambiguous, even if RMS is small.

**Circle/arcs:** fit a support plane, project, obtain an algebraic initial circle, refine orthogonal radial residuals. Unwrap angle following boundary connectivity; retain arc extent and direction. Reject near-collinearity, insufficient coverage and implausible radius sensitivity. A full ring needs closure evidence, not merely similar first/last points. Shared line-to-arc endpoints and tangency constraints are solved jointly when justified.

**Cone (extension):** initialize axis from normal-space statistics and neighboring circular sections; fit apex, unit axis and half-angle. For selected nappe, `z=a·(p-v)>0`, `rho=||(I-aa^T)(p-v)||`, signed generatrix distance `rho*cos(alpha)-z*sin(alpha)`. Validate finite support and normals; compare cylinder and plane alternatives. Reject ill-conditioned far-away apex estimates and apex-crossing supports until singular trim handling exists.

**Sphere (extension):** algebraic center/radius seed followed by `||p-c||-r` geometric least squares. Require sufficient two-dimensional angular coverage; small caps can be confused with a plane or cylinder. Surface seam/pole topology is a separate builder requirement.

**Selection:** hard gates first (distance, normal consistency, topology, coverage, conditioning), then a documented complexity/evidence score. Cross-validate across spatial/angular bins and perturb coordinates within declared quantization bounds to estimate sensitivity. A score is a heuristic ranking, not a calibrated probability. Report fit residuals, ambiguity margin and evidence separately. Prefer abstention over inventing curvature; never classify by normal variation alone.

A regular polygon/cylinder collision fixture must produce an ambiguous result in `conservative` mode. `cad-origin` mode may prefer a smooth explanation under an explicitly recorded prior, and a per-region user decision may resolve it. Benchmarks must state the mode, and ground-truth labels must never be fed to the reconstructor.

### 8.6 Shared analytical boundaries and topology reconciliation

This is a first-class stage, not an incidental sewing step.

- Derive interface chains from source region adjacency. Fit/intersect **neighboring surfaces only**, not every pair of infinite primitives.
- Plane-plane: direction `a=normalize(n1×n2)`; solve the two plane equations with a gauge near the source boundary for a point on the line. Parallel/coincident cases require shared-surface handling or rejection.
- Plane-cylinder with plane normal parallel to axis: exact circular rim. Jointly reconcile radius/center and planar-hole boundary; replace both sides with the same circle.
- General plane-cylinder: ellipse or degeneracy, not necessarily circle. Unsupported in initial cylinder reconstruction; diagnose before kernel build.
- Tangent plane-cylinder (fillet side): ordinary intersection is ill-conditioned/double. Construct the contact generatrix from fitted center/radius/plane offsets, and validate it against the source contact chain.
- Triple/multi-face vertices: solve incident surface/curve constraints jointly near the original junction, with displacement limits. More than three noisy planes need constrained least squares and consistency checks, not arbitrary pairwise intersections.
- Build one shared edge for each interface chain; face-local edge uses reference that identity with correct orientation. Periodic seams may use the same edge twice within one face, with two pcurves.
- Reparameterize boundaries on each surface; unwrap cylinder angle consistently and split across a chosen seam when required. Check UV loops for self-intersection, correct winding and material-side coverage. Never fill a missing angular strip by using a bounding rectangle.
- Joint optimization may adjust fitted parameters within budgets to close gaps. Preserve measured and adjusted values separately. Reject incompatible constraints rather than hiding them in kernel tolerances.

For planar MVP, preserve source-derived topological vertices and chains; solve common corners against all incident planes, then construct shared line edges. Validate endpoint order, no edge collapse, and no wire intersections after reconciliation.

### 8.7 Mechanical feature recognition

Build a region adjacency graph with convex/concave/tangent relations, shared boundary types, support dimensions, coaxiality and material-side evidence. Recognizers emit candidates; they do not mutate the model.

| Feature | Required evidence and native route |
|---|---|
| Through hole | Concave cylindrical wall, supported openings, axis continuity and material/void classification; native cylindrical cut/hole through an identified base |
| Blind hole | Cylindrical wall plus terminal floor or supported drill cone and one opening; measured depth; cut limited to inferred extent |
| Boss | Convex cylinder and attachment/cap evidence; add/extrude cylinder when base body is known |
| Counterbore | Coaxial cylinders of different radii, annular shoulder and consistent void side; stepped cut |
| Countersink | Coaxial cone + bore with valid mouth/transition boundaries; conical cut or native hole parameters |
| Chamfer | Planar strip between supports, constant section/setback and consistent finite extent; recover sharp support intersection then native chamfer |
| Fillet | Cylindrical band tangent to two planes with correct material-side branch; Section 9 |
| Extrusion | Matching translated planar end profiles and side geometry invariant along direction; native prism/extrude |
| Pocket | Planar floor, surrounding walls, opening and supported depth in a known base; subtract an extruded closed profile |

Use oriented normals plus closed-solid point classification/probes to distinguish inside/outside. Circular boundaries alone cannot distinguish a hole from a boss or internal void. Open meshes lack sufficient material evidence and get reduced-confidence analysis only.

### 8.8 Dependency planning

Start with a deliberately small grammar: base extrusion/primitive or imported analytical base → additions/cuts → chamfers/fillets. This is a preference, not a universal modeling order. Operations may consume or split edges, so use an explicit dependency/conflict graph and bounded alternative plans when ordering matters.

Two candidates consuming the same transition region conflict unless explicitly modeled as a composite feature. Do not apply both or silently skip the lower score. Record unresolved conflicts; choose a geometry-only route if it is independently valid. Cycles require a joint feature group or abstention, not arbitrary topological sorting.

Rank equivalent valid plans by supported geometry, dimensional evidence, fewer operations and stable editable references. Validate each accepted operation transactionally. An imported analytical base plus editable holes/fillets is a useful hybrid history, but label the base as nonparametric.

### 8.9 Kernel construction, healing and export

Use the pinned binding's equivalents of `BRepBuilderAPI_MakeVertex/MakeEdge/MakeWire/MakeFace`, `BRepBuilderAPI_Sewing`, `BRepBuilderAPI_MakeSolid`, `BRepCheck_Analyzer`, `BRepLib`, `ShapeFix_*`, `BRepFilletAPI_MakeFillet`, boolean builders, and `STEPControl_Writer/Reader`. Verify actual Python signatures in T01; bindings differ by version.

Build geometry and shared topology from the IR, not one CAD face per triangle. Ensure curve-on-surface representations and 3D curves are consistent (`SameParameter` as appropriate), including periodic seams. Assemble shells; audit free/nonmanifold edge uses, face orientation, shell intersections and material containment before declaring solids. `MakeSolid` success alone does not establish a valid volume. Disjoint bodies form a compound; nested cavity shells belong to their containing solid, not independent positive-volume solids.

Controlled recovery sequence:

1. Reorder correctly identified wires and fix orientation without changing intended geometry.
2. Rebuild inconsistent pcurves/parameter ranges and audit their residuals.
3. Sew at initial tolerance; permit a finite configured retry schedule only up to the approved cap.
4. Apply specific ShapeFix operations with documented limits, then compare pre/post geometry, topology and entity tolerances.
5. If closure/accuracy still fails, return failure with checkpoint artifacts. Do not fill holes or increase tolerances until the checker stops complaining.

Audit B-rep validity, shell closure, material orientation, self-intersections and every stored vertex/edge/face tolerance. STEP write to a temporary output, check writer status, re-import, repeat validity/count/units/bounds/geometry checks, then atomically publish the final file. Successful serialization alone is not success.

## 9. Fillet reconstruction decision and mathematics

### 9.1 Which route is preferable?

**Use both, for different output goals.** Recover a direct analytical fillet band first as the geometry hypothesis. Prefer sharp-body recovery followed by a native fillet when the supports, finite sharp edge, end conditions and operation identity are sufficiently constrained and replay passes validation. This provides real radius editability. Retain direct analytical reconstruction as a valid level-2 result when history is ambiguous or native replay fails but the trimmed boundary is independently correct.

| Situation | Preferred route |
|---|---|
| Isolated straight blend, two known planes, simple planar ends, stable sharp body | Sharp recovery + native fillet, validated against direct hypothesis and mesh |
| Same geometry but original history not unique | Native inferred fillet if replay is sound; label history inferred |
| Correct cylindrical band, missing/ambiguous base body | Direct trimmed analytical surface if full boundary topology is supported |
| Native fillet changes end caps, propagates beyond intended edge, or fails | Roll back; direct geometry only if it passes independent full validation |
| Interacting blends, corner patches, curved underlying edges | Defer native reconstruction; analytical route only for supported exact patch families/topology |
| Variable-radius, arbitrary freeform or weakly sampled transition | Unsupported/ambiguous; no forced constant-radius fit |

Native filleting is not intrinsically more accurate: it imposes a model and may generate a different end blend. Direct reconstruction is not automatically easier: reliable trims and tangencies are still required. A direct cylinder face with a recorded radius does not by itself constitute a native editable fillet feature.

### 9.2 Recover arbitrary-angle straight-edge fillets

Let the supports be unit-normal planes `n1·x=d1`, `n2·x=d2` with consistent material orientation.

1. Compute `a=(n1×n2)/||n1×n2||`. Reject near-parallel/antiparallel supports when condition/sensitivity exceeds configured limits.
2. Choose a cross-section gauge `a·x=t0` near the transition centroid. Solve the two plane equations plus this gauge for the sharp-edge point `q`. The theoretical infinite edge is `q+t*a`.
3. Project the candidate vertices into the plane perpendicular to `a`, then fit a circle with geometric residuals. Fit multiple axial bands and compare centers/radii. Triangle-plane section points lie on chords, so their sagitta is not an error-free circle sample; use original vertices for final radius fitting.
4. The fillet center axis must be parallel to `a`. For each signed offset branch `(s1,s2)` in `{−1,+1}²`, solve

   `n1·c=d1+s1*r`, `n2·c=d2+s2*r`, `a·c=t0`.

   This gives a cross-section center on the intersection of the radius-offset planes. Jointly refine `r` and supported plane parameters within their uncertainty budgets, with all original supports retained in validation.
5. Tangency points in this section are `ti=c-s_i*r*n_i`. Contact lines are `ti+t*a`. Compare these against observed interface chains, including extents and gaps. Candidate normals must trace the expected angular interval between contacts monotonically at the appropriate discretization scale.
6. Select branch and swept arc from source support, outward normals and material-side probes. Plane normals alone do not identify the physical wedge. Internal/external fillets use the same offset equations with different branch/material evidence.
7. For a chosen wedge interior angle `alpha` in `(0,pi)`, the geometric center distance from the sharp corner is `r/sin(alpha/2)` and setback along each support is `r*cot(alpha/2)`. Use these as cross-checks only after defining the wedge; do not substitute the unsigned angle between arbitrary plane normals.
8. Recover finite edge endpoints from terminal faces/support boundaries. End geometry must be constrained, not extrapolated indefinitely. Require sufficient axial overlap and no collisions with unrelated nearby geometry.

### 9.3 Recover and replay the sharp solid

- Remove the candidate band from a copy of the topology IR.
- Extend its two support face domains to the recovered sharp intersection; rebuild shared wires and adjacent terminal-face boundaries. This may require editing the terminal face loop that formerly contained a circular arc.
- Detect overlapping extensions, negative/zero-thickness regions and unrelated topology changes. An unbounded mathematical plane intersection is not a recovered solid.
- Build and validate the pre-fillet body. Preserve all unaffected regions and their provenance.
- Select the sharp edge by incident support IDs, line direction/location, endpoints and parameter interval. If multiple edges match, abstain rather than take the first kernel index.
- Apply `BRepFilletAPI_MakeFillet` with the fitted radius, inspect completion and faulty contours, and inspect which edges/faces changed. Prevent uncontrolled tangent-chain propagation.
- Validate local transition, end caps, unaffected surfaces, global distances, material volume and final stored tolerances.
- Save the successful operation and references in the recipe. If it fails, restore the pre-operation checkpoint and evaluate the direct analytical route as a separately reported result.

Phase 3 guarantees only isolated blends with straight edges and simple supported ends. Multi-edge rounded boxes with three-way corner patches belong to the interacting-fillets extension, even if the kernel can create them in one call.

## 10. Critical pseudocode

### 10.1 Whole-region plane growth

```text
segment_planes(mesh, topology, policy):
    available := all valid triangle IDs
    regions := []
    for seed in stable_seed_order(mesh):
        if seed not in available: continue
        candidate := BFS_edge_connected(seed, available,
            vertex_distance_to_frozen_seed_plane <= fit_tol AND
            normal_angle_to_seed <= plane_angle)
        plane := weighted_orthogonal_plane(candidate)
        valid, rejected := validate_all_triangles(candidate, plane, policy)
        for component in connected_components(valid):
            refit_and_split_until_valid(component, bounded_iterations)
            commit only globally valid connected regions
        leave rejected triangles available for other seeds
    repeat bounded adjacent-region merges:
        fit union; merge only if every claimed vertex/normal passes
    ensure each triangle has exactly one region or explicit unresolved status
    return regions
```

### 10.2 Shared boundaries

```text
build_boundary_ir(regions, mesh_topology):
    interfaces := collect_halfedges_with_different_region_across_twin()
    junctions := vertices_where_incident_region_set_or_chain_branch_changes()
    chains := maximal_interface_chains_between_junctions()
    for chain in stable_order(chains):
        curve := fit_or_intersect_supports(chain)
        validate curve and source support; retain endpoint constraints
    solve shared junction coordinates against ALL incident supports
    simplify each chain once, preserving junctions and loop topology
    for region:
        loops := traverse_oriented_chain_uses(region)
        validate_simplicity_closure_containment(loops)
        construct exterior/hole hierarchy and UV curves
    assert every interface uses the same global edge identity on both sides
    return TopologyIR
```

### 10.3 Primitive competition

```text
recognize(candidate_support):
    hypotheses := fit_supported_families(candidate_support)
    for h in hypotheses:
        compute vertex residual, normals, domain coverage, conditioning
        compute held-out spatial-bin residual and parameter sensitivity
        reject h if any required hard gate fails
    compare surviving smooth hypotheses with planar/faceted explanation
    if indistinguishable under declared intent policy:
        return ambiguous(hypotheses, reason="nonidentifiable_geometry")
    winner := best_supported_hypothesis_with_clear_margin()
    assign only its validated connected support
    preserve all remaining support as unresolved
```

### 10.4 Fillet transaction

```text
recover_fillet(candidate, model, backend):
    direct := fit_offset_plane_constrained_cylinder(candidate)
    if not direct.meets_geometry_gates: return rejected_or_ambiguous
    sharp_ir := extend_supports_and_terminal_faces(model, direct)
    if sharp_ir is ambiguous: return independently_validate_direct_route()
    sharp := backend.build(sharp_ir)
    require valid sharp body and unchanged unrelated geometry
    edge := unique_semantic_edge_match(sharp, direct.sharp_edge)
    trial := backend.apply(sharp, NativeFillet(edge, direct.radius))
    if trial.valid AND local_and_global_checks_pass(trial):
        return feature_reconstruction(trial, inferred_recipe)
    record failure and discard trial
    return independently_validate_direct_route_or_fail()
```

### 10.5 Validation and publication

```text
publish_result(shape, raw_mesh, config):
    kernel_report := audit_shape_topology_and_entity_tolerances(shape)
    if not kernel_report.passes: return failed
    distance_report := bidirectional_adaptive_distance(shape, raw_mesh)
    if distance_report.failed_or_inconclusive: return failed_or_partial
    check dimensions, coverage, material components and configured budgets
    write temporary STEP; require successful kernel writer status
    reread STEP and validate units, topology, geometry and face inventory
    if all checks pass: atomically publish STEP and success report
    else: keep diagnostics, never label export as successful reconstruction
```

## 11. Failure modes and recovery boundaries

| Failure mode | Detection | Required behavior |
|---|---|---|
| Unknown units | No units supplied | Analysis can use raw units; physical reconstruction/export requires `--units` or explicit `--assume-units` |
| Lost float32 precision / huge offset | Source ULP versus requested tolerance | Report precision limitation; centering cannot repair already lost information |
| Degenerate/duplicate/sliver facets | Area, duplicate keys, aspect/altitude tests | Record exact cleanup; retain or reject ambiguous thin geometry |
| Winding contradictions | Halfedge orientation propagation | Stop solid path; preserve diagnostics |
| Open/nonmanifold/bow-tie mesh | Edge incidence and vertex links | Analysis allowed; no success-solid declaration |
| T-junction or coincident double shell | Spatial/topological audit | Explicit unsupported or bounded split repair; never blind welding |
| Self-intersections | Broad phase plus intersection predicates | Reject affected solid; no generic auto-repair |
| Nested shells/touching bodies | Shell containment and contact tests | Correct material grouping or explicit unsupported; do not invert every component independently |
| Gradual segmentation drift | Whole-region plane residuals | Split/refit; never trust adjacency transitivity alone |
| Hole lost by simplification | Loop nesting, topology and distance tests | Restore chain; preserve narrow features |
| Disagreeing fitted surfaces | Shared-boundary constraint residual | Joint bounded adjustment or failure; no artificial tolerance inflation |
| Low-coverage primitive / near-parallel supports | Conditioning and perturbation sensitivity | Ambiguous, with parameter interval/reasons |
| Polygon mistaken for circle | Competing exact planar explanation | Conservative abstention or explicit intent assumption |
| Cone/cylinder/sphere confusion | Competing models and coverage | Require clear evidence; keep alternatives |
| False fillet versus chamfer | Curvature samples, offset/tangency gates | A single planar chamfer cannot establish circular curvature |
| Periodic seam/pole error | UV loop and edge-use audit | Rebuild seam/pcurves within budget; unsupported singular case otherwise |
| Kernel builder/fillet failure | Completion flags, exceptions, faulty contours | Bounded retry or transactional rollback; record operation and parameters |
| Nominally valid but inaccurate shape | Global distance and tolerance audits | Reject; validity is not accuracy |
| Missing/extra material despite close surfaces | Coverage, topology, volume and material probes | Reject or report partial; surface RMS alone is insufficient |
| Feature selector changes after edit | History mapping and unique semantic rebind | Explicit unresolved reference; never silently bind a different edge |
| Timeout/native crash | Isolated worker exit and stage checkpoint | Failed run with reproducible diagnostics; UI survives |

Diagnostics carry code, severity, stage, component/region/feature IDs, measured value, limit and suggested actionable adjustment. Examples: `INPUT_UNITS_REQUIRED`, `NONMANIFOLD_EDGE`, `FIT_UNDERCONSTRAINED`, `BOUNDARY_INCONSISTENT`, `FILLET_END_UNSUPPORTED`, `KERNEL_TOLERANCE_EXCEEDED`, `VALIDATION_INCONCLUSIVE`.

## 12. Validation and benchmarking strategy

### 12.1 Metrics

Record raw and post-cleanup triangle counts, vertex/component counts, output face/edge counts by surface type, `reduction = 1 - faces/triangles`, compression ratio, STEP size, analytical area coverage, unresolved area, runtime per stage, total runtime and peak resident memory including native allocations/worker processes.

Geometry metrics:

- Relative and absolute volume deviation when both inputs are valid closed oriented material domains; otherwise null with a reason. Do not fabricate volume for an open mesh.
- Relative/absolute surface area deviation.
- Both directional sampled maximum and area-weighted RMS surface distance; approximate symmetric Hausdorff `max(h(M,C), h(C,M))` with explicit method, density and resolution.
- Parameter errors for recovered radius, axis direction/location, hole diameter/depth, plane offset and fillet radius when ground truth exists.
- Solid validity, free/nonmanifold edge counts, shell/material component count, genus/topology checks where applicable and maximum entity tolerance.
- Recognition precision/recall/F1 per feature family, boundary-aware region overlap, ambiguity/abstention rate, coverage and false acceptance. Match features geometrically, not by history-node names.
- Editability: parameter replay success, edit-and-recompute success, reference stability, and number/fraction of actual native operations. Compact B-rep count alone is not an editability metric.

Report mesh deviation and ground-truth CAD deviation separately. Analytical recovery can legitimately increase volume relative to an inscribed tessellated cylinder while matching the original CAD better. Volume/area gates for curved cases use fixture-specific tessellation-aware budgets; they are not a fixed zero-deviation requirement.

### 12.2 Distance computation

Vertex-only comparison and nearest-vertex KD-tree distances are insufficient. Mesh→CAD uses points on triangles and constrained closest-point distance to trimmed CAD faces/edges, not their infinite underlying surfaces. CAD→mesh uses points on trimmed faces and triangle-distance queries through a BVH/spatial index.

Sample interiors by area, plus edges, vertices, narrow features, seams and trim neighborhoods. Use deterministic stratified sampling for RMS. Refine high-error/large cells adaptively for maxima. Retessellating the CAD for comparison adds its own error; report deflection and check that all faces were meshed.

A sampled maximum is a lower estimate of the true maximum. For a certified bound where practical, exploit the 1-Lipschitz distance function: for each source triangle cell with representative `x` and covering radius `h`, the target distance is at most `d(x,target)+h` (plus query uncertainty). Refine until the upper bound is under budget or a sample exceeds it. For the CAD side, use bounded analytical parameter patches or a certified surface-to-tessellation bound plus triangle bounds. Kernel meshing deflection alone must not be presented as a mathematical certificate without verification.

Default reports distinguish `sampled`, `bounded`, `failed`, and `inconclusive`. MVP planar faces permit triangle-cell bounds directly. For curved families without a certified bound, publish explicitly approximate Hausdorff with convergence checks and a conservative validation margin; do not claim a guaranteed global maximum. Exhausted refinement budgets yield inconclusive status in strict-validation mode.

### 12.3 Synthetic corpus

Generate CAD, tessellations and semantic ground truth programmatically. Save original BREP/STEP, feature parameters, units, transforms, kernel version and tessellation settings. Preserve triangle→source CAD face labels in a private test manifest for scoring only; the reconstruction process receives the STL and user policy, not those labels.

Required fixtures:

- Cubes/rectangular prisms with dense planar subdivisions and both STL encodings.
- Concave L/U profiles, multiple polygonal holes, islands, nonconvex solids, disconnected coplanar regions.
- Arbitrary rotations, wedges and oblique planar junctions; intentional tiny planar design faces.
- Cylinders: full/partial, rotated, long/thin, coarse/fine, open patches and oblique end planes.
- Plates with through holes, flat-bottom blind holes, bosses, counterbores and countersinks.
- Chamfers and single-edge filleted blocks; both distinguishable and deliberately ambiguous coarse cases.
- Internal and external plane-plane fillets, interior wedge angles 30/60/90/120/150 degrees, multiple radii and simple ends.
- Negative cases with nearly parallel supports, radius changing along axis, interrupted tangency and unsupported end blends.
- Interacting features, intersecting holes and three-way fillet corners (expected unsupported until their milestone).
- Nonmanifold edges/vertices, holes, flipped triangles, duplicate/opposite facets, T-junctions, intersecting shells and nested cavities.
- Regular polygon prisms (including high-sided ones), chamfers sampled like short arcs, bent strips, ellipses and noncircular profiles.

Use at least three measured tessellation resolutions per curved model; initial chord-deflection targets `D*1e-3`, `D*1e-4`, `D*1e-5`, with angle settings recorded. Planar triangle-density tests require explicit coplanar subdivision because reducing mesher deflection may not add triangles to a plane. Export to STL and reimport to include float32 quantization effects.

Perturbation matrix: face order, vertex order, diagonal flips/retriangulation, rigid transforms, scale/unit equivalence, coordinate offsets, bounded noise and dropped facets. Noisy cases test rejection unless the configured tolerance explicitly permits them.

### 12.4 Test layers and execution

1. Unit tests for geometry and graph invariants with analytically known answers.
2. Integration tests for pipeline stage handoffs and source accounting.
3. Kernel tests for shared edges, holes, periodic seams, solid assembly, fillets and STEP round trip.
4. Metamorphic tests: rigid transforms preserve recovered dimensions; unit changes commute with reconstruction; triangle density/order does not alter planar topology.
5. Regression fixtures minimized from actual failures, with explicit expected success/ambiguity/rejection.
6. End-to-end benchmarks on generated and separately licensed real parts; hold out some parameter combinations to prevent tuning exclusively to golden models.

Avoid using only one OCCT-based generator as the oracle: compare primitives against closed-form dimensions/volume/area, retain hand-authored meshes, and include an independent CAD-import check for release artifacts. Different kernels are desirable for a small manual interoperability corpus but not a mandatory paid test dependency.

CI commands after implementation: `uv sync --locked --extra dev`, `uv run ruff check .`, `uv run mypy src/fastcad`, `uv run pytest tests/unit tests/integration tests/regression`. Run GUI/native document jobs separately with explicit extras and supported display/runtime setup. Nightly full tessellation/noise/performance matrices; pull requests run the small deterministic core suite. Pin kernel and BLAS threading in reproducibility jobs.

Performance benchmarks run in fresh subprocesses, include warm-up separately, repeat at least five times, report median/range or p95, machine/OS/CPU/RAM, lock hash and stage timers. Measure peak RSS, not only `tracemalloc`. No benchmark result is populated until actually measured.

Provisional engineering target: a 100k-triangle planar part with at most 100 design faces completes full reconstruction/validation/export in 30 seconds and under 2 GiB RSS on a documented 8-core x86-64/16 GiB Linux reference machine. Treat this as a target to calibrate, not a current performance claim. A 1M-triangle segmentation-only run is a later stress target. Correctness gates remain mandatory even if performance targets need revision.

## 13. Milestones and explicit acceptance criteria

All phases inherit: complete source accounting, explicit unit provenance, no silent fallback, versioned reports, tests, documented limits and final geometry checks. Acceptance thresholds below are release gates on the declared supported corpus, not promises for arbitrary STL files.

### Phase 0 — foundations and feasibility spikes

- Reproducible Python 3.12 environment resolves compatible OCP/CadQuery pins; headless import succeeds.
- Spike constructs a six-face box, a planar face with an inner wire, a cylinder with shared circular rims, and a simple non-right-angle native fillet; each passes kernel validity and STEP reimport.
- Record unsupported binding/API details, license manifest and platform wheel matrix.
- Validate distance-query approach on a box/cylinder with known perturbations; demonstrate it detects a face-interior error missed by vertex-only tests.
- Spike artifacts are small tests/utilities, not production reconstruction shortcuts. A failed spike triggers an architecture/scope decision before dependent work.

### Phase 1 — planar MVP

- CLI can inspect/segment/reconstruct declared polyhedral STL and export validated STEP.
- Cube/prism: exactly six planar faces and one solid; independent of dense triangulation, rigid orientation and STL encoding.
- Concave profiles and multiple polygonal through-holes retain loops, material topology and expected design-face count; disconnected solids remain distinct.
- Every accepted fixture has closed manifold B-rep, correct orientation, no dropped regions, no unintended triangle-face output and stored tolerances within cap.
- On clean planar fixtures: bounded bidirectional maximum deviation `<=E`; RMS `<=E/3`; volume/area deviations satisfy fixture-specific first-order bounds, initially `|ΔV| <= 2*A*E` and `|ΔA| <= 4*L*E` for fixtures with known total design-edge length `L`, with degenerate shapes excluded. These are regression budgets, not universal geometry theorems.
- Dimensions and transforms are independently checked. Roundtrip geometry difference is within the kernel/export budget.
- All invalid fixtures return named errors; unsupported curves/nested cavities never yield misleading success.
- Proposed 100k performance target measured and results documented; if missed, publish profiling and an explicit revised target rather than remove validation.

### Phase 2 — analytical planes/cylinders

- Under recorded CAD-origin intent policy, a full cylinder is one cylindrical side and two planar caps (three faces); radius/axis meet fixture limits across three tessellation resolutions.
- Plate with one isolated circular through-hole: one cylindrical wall, correct planar-hole wires, valid closed solid and compact face inventory. Flat blind holes and bosses get explicit feature candidates and correct material-side classification.
- Initial dimensional gate on well-conditioned synthetic cases: radius/depth absolute error `<= max(5*q, E/4)`, where `q` is recorded coordinate quantization scale; axis direction `<=0.1 degree`. If quantization makes the requested budget infeasible, the case is marked unsupported/inconclusive rather than relaxed silently.
- Exact thresholds are fixed in fixture manifests before comparison. Mesh surface deviation still obeys configured `E`; coarse cases can be deliberately rejected when sagitta exceeds it.
- Conservative-mode collision pairs remain ambiguous; all intentional polygon negatives avoid automatic smoothing. No falsely accepted curved features on the curated negative suite. Report recall and abstention on the positive suite; target precision >=99% and recall >=95% on sufficiently sampled, declared-domain cases.
- Periodic seams, partial-cylinder trims and shared circle identities pass dedicated integration tests. Oblique trims unsupported until ellipse handling is implemented.
- **Phase 2 extension gate:** supported cones/spherical caps and cone-based countersinks have the same topology/residual gates. Primitive fitting alone does not qualify as reconstructed support.

### Phase 3 — mechanical operations and isolated fillets

- Recognize/replay planar chamfers and isolated constant-radius plane-plane fillets with supported planar ends.
- External and internal cases at 30/60/90/120/150-degree wedge angles meet radius gate from Phase 2 and global/local deviation budgets.
- Sharp pre-feature body and final body both valid; theoretical sharp axis/endpoints match fixtures within declared budgets; unaffected regions remain within original tolerances.
- At least one prismatic fixture with a hole/pocket plus a noninteracting fillet runs via a dependency DAG and records native operations.
- Radius edit of ±10% within each fixture's documented feasible interval rebuilds a valid body and matches a separately generated edited CAD oracle within dimensional budgets. This proves a parameter controls an operation rather than a display label.
- Native replay failures roll back; direct analytical output is separately labeled boundary-only. Interacting/variable-radius/ambiguous fillets yield explicit statuses.
- No native operation may be accepted solely because OCCT `IsDone()` or `BRepCheck` passes.

### Phase 4 — GUI

- Import, camera navigation, original/reconstructed overlays and synchronized side-by-side views work on the supported desktop target.
- Display planar/primitive labels, feature highlights, residual legends, unsupported regions and dimensional units; picking resolves stable source/candidate IDs.
- Accept/reject/adjust decisions and tolerance changes rerun the same backend used by CLI; equivalent settings produce equivalent geometry and reports.
- Computation runs in a worker process. UI remains responsive (target event-loop stalls under 100 ms during work); progress and cancellation are visible; native worker crash produces an actionable failure without losing the project.
- Save/reopen inspection state and export validated STEP/report. Cancellation never publishes incomplete output as success.

### Phase 5 — parametric reconstruction/export

- Save/load versioned feature graph and parameter constraints; dependency recomputation is deterministic for the pinned environment.
- Generate readable CadQuery scripts for the supported operation subset and verify replay.
- Export FreeCAD native sketches/pads/pockets/holes/chamfers/fillets where supported. Reopen `.FCStd`, edit at least one dimension and one fillet radius, recompute and compare to independent edited reference models.
- Unresolved native references stop with a diagnostic; topology indices are not the only selectors.
- Imported-base/hybrid histories and unsupported operation types are clearly labeled. No generic feature-tree recovery claim.

## 14. Ordered implementation work packages

Each row is a bounded execution task with explicit dependencies and a completion check. The executor should implement one task at a time in dependency order; tasks at the same dependency depth can be worked independently if explicitly assigned. Each task includes its own relevant tests/docs and leaves the project runnable. Do not implement future task placeholders to satisfy a superficial file tree.

| ID | Depends on | Deliverable | Completion check |
|---|---|---|---|
| T01 | — | Stack/license/reuse spike; lock compatible environment; inspect baseline project source at pinned commits | Phase 0 packaging and kernel examples pass; decisions recorded |
| T02 | T01 | Package scaffold, CLI entry point, typed configs, diagnostics, units and run manifest | Editable install and inspect-command smoke test; invalid config fails clearly |
| T03 | T02 | Core IR, artifact serialization/versioning, source provenance | Roundtrip array/JSON data; no pickle/object serialization; schema mismatch test |
| T04 | T03 | STL loader, original precision/units accounting | ASCII/binary/truncated/nonfinite fixtures; coordinates preserved |
| T05 | T04 | Exact dedup/degenerate policy and winding preprocessing | Provenance conserved; only allowed changes; adverse thin-gap tests |
| T06 | T05 | Halfedge/CSR topology, components, edge/vertex manifold audits | Known incidence and bow-tie/T-junction diagnostics |
| T07 | T06 | Mesh intersection/containment diagnostics and solid eligibility | Open/intersecting/nested/touching cases classified correctly |
| T08 | T03 | Numeric frames, weighted plane fit and tolerance policy | Transform/unit/quantization and conditioning tests |
| T09 | T06,T08 | Whole-region planar segmentation and bounded merging | Dense box gives six regions; bent strip does not become one plane |
| T10 | T09 | Boundary traversal, containment hierarchy and shared-chain simplification | Concavity/holes/islands/pinches; no dropped design vertices |
| T11 | T10 | Planar shared-topology reconciliation IR | Shared corners/edges identical; incompatible constraints rejected |
| T12 | T01,T11 | OCP planar face/shell/solid builder and bounded recovery | Six-face box, concave prism, polygonal tunnel, multiple solids |
| T13 | T01,T03 | Synthetic generator, private ground-truth labels and manifests | Deterministic fixtures and STL export/reimport; closed-form oracle checks |
| T14 | T12,T13 | Bidirectional validation, topology/material checks and metrics | Known deviations detected; planar max bound/refinement tested |
| T15 | T14 | STEP writer/reimport validator, CLI reconstruction/report/status contract | Clean output published only after checks; failures retain diagnostics |
| T16 | T15 | MVP regression matrix, benchmark runner, README/architecture/examples | All Phase 1 gates; measured results and limitations published |
| T17 | T09,T14 | Curved-band proposals, typed fit reports and hypothesis competition | Residual/conditioning/coverage tests; polygon ambiguity preserved |
| T18 | T17 | Circle/cylinder fitters with refinement and sensitivity | Rotated full/partial cases, low-coverage rejection, sagitta distinction |
| T19 | T18,T11 | Shared circular trims, cylinder UV/seam topology | Cylinder and plate-hole IR closes without independent rim drift |
| T20 | T19,T12 | Analytical mixed planar-cylinder B-rep construction | Three-face cylinder; through/blind-hole and boss boundary fixtures |
| T21 | T20 | Hole/boss feature recognizers and material-side evidence | Through/blind distinction; no boss/hole inversion; confidence diagnostics |
| T22 | T21,T16 | Phase 2 release benchmarks, negative corpus and documentation | All core Phase 2 gates and precision/recall/abstention report |
| T23 | T22 | Cone/sphere fits plus supported trim builders; ellipse trim handling as separate subtask | Extension families pass same gates; unsupported singularities remain explicit |
| T24 | T23 | Counterbore/countersink recognizers and grouped parameters | Coaxial shoulder/entry fixtures; incorrect composite matches rejected |
| T25 | T21 | Operation DAG, conflict selection, semantic selectors and transactions | Replay simple base+cut; cycles/conflicts/ambiguous references diagnosed |
| T26 | T25 | Extrusion/pocket/base-family recognition and native execution | Restricted prismatic parts replay with measured parameters |
| T27 | T25,T18 | Plane-plane chamfer/fillet hypotheses and sharp-edge math | Arbitrary-angle/internal/external sections, radius sensitivity, chamfer negatives |
| T28 | T27,T11 | Finite sharp-body recovery including terminal face rewrites | Supported ends close; ambiguous/interacting ends rejected |
| T29 | T28,T25 | Native fillet/chamfer application and direct-route comparison | Transactional validation; radius edit test; failures preserve geometry-only option |
| T30 | T29,T26 | Phase 3 feature corpus, benchmarks and limits | All Phase 3 gates; native versus direct success rates reported separately |
| T31 | T22 | Worker protocol, progress/cancel, project decisions and cache invalidation | CLI/worker equivalence, timeout/crash tests, no stale results |
| T32 | T31 | PySide6/PyVista viewer, picking, labels, compare panels | Mesh/region/feature identity verified through UI integration tests |
| T33 | T32,T30 | Inspector, accept/reject/adjust, tolerance reruns and export | All Phase 4 workflows; responsiveness/cancellation measured |
| T34 | T30 | Persistent editable recipe, parameter constraints and downstream rebuild | Reopen/replay/edit supported graph without triangle input dependence |
| T35 | T34 | CadQuery script exporter with supported-operation registry | Script replay and edit compare against kernel target |
| T36 | T34 | Separate-process FreeCAD native exporter and reference binding | Real native features reopen/edit/recompute; hybrid bases identified |
| T37 | T35,T36,T33 | Phase 5 interoperability, editability benchmarks and release docs | All Phase 5 gates; reproducible end-to-end demonstration |

T23–T24 extensions do not block isolated plane-plane fillet work (T25–T30) unless the selected fixture actually uses those geometries. Do not couple all later recognition to cone/sphere completion. T31–T32 can start after the cylinder core while feature work continues, if execution resources are explicitly assigned.

### 14.1 Execution starting instructions

1. Read this document; confirm the repository is still empty or inspect any subsequent work before scaffolding.
2. Execute T01–T03, choose the tested lock and record binding signatures. Do not install latest OCP beside incompatible CadQuery.
3. Build T04–T12 with tiny analytic fixtures and complete T13–T16 before expanding scope.
4. Keep every stage inspectable through artifacts and diagnostics; implement final validation early enough to constrain builders.
5. Stop each milestone at its acceptance gate. Do not compensate for failures by broadening tolerances, silently changing units or adding a faceted fallback.

## 15. CLI and desktop contracts

Proposed CLI:

```bash
fastcad inspect part.stl --units mm --report inspect.json
fastcad segment part.stl --units mm --artifacts out/segments
fastcad reconstruct part.stl --units mm --model-family polyhedral \
  --max-deviation 0.01 --output out/part.step --report out/report.json
fastcad reconstruct bracket.stl --units mm --intent cad-origin \
  --mode analytic --max-deviation 0.02 --artifacts out/run --output out/bracket.step
fastcad validate out/bracket.step --reference bracket.stl --units mm \
  --max-deviation 0.02 --report out/validation.json
fastcad benchmark --manifest benchmarks/manifest.json --output out/bench
fastcad replay recipe.json --output out/replayed.step
```

The first three commands are MVP requirements; others arrive with their stages. Options with dimensional values use declared mm processing units and clearly document conversion. A config file can hold complete policies; CLI options override it and resolved configuration is saved.

CLI logging/progress goes to stderr; stdout contains the final JSON report or explicitly requested machine-readable output. Exit codes: `0` complete success, `2` partial/unsupported/ambiguous geometry, `3` invalid input/configuration, `4` reconstruction/validation failure, `5` internal/worker failure, `130` cancelled. Diagnostics identify the reason beyond the code. On a failed run, publish no default final STEP; an explicitly requested diagnostic shell export is named/labeled separately.

Desktop uses the same configurations and artifacts. Layout: model/source tree on left; central synchronized viewports with mesh/segmentation/analytical/reconstruction modes; right inspector with candidate parameters, assumptions and errors; bottom stage log. Unsupported areas get a distinct legend, not the color of a successful primitive. Tolerances display dimensional units and separate angular controls. Parameter overrides rerun constraints and validation rather than merely moving a render actor.

Numerical/kernel work runs in an isolated process; the UI receives progress and serialized render arrays/IDs, not mutable kernel objects. Use cooperative cancellation between stages and hard worker termination for stuck kernel calls, with checkpoint-aware cleanup. FreeCAD export runs in its own environment to avoid OCP/FreeCAD native-library conflicts.

## 16. Technical risk register and mitigation

| Risk | Severity | Mitigation / decision gate |
|---|---|---|
| Good primitive fits but invalid topology | Critical | Shared topology IR, constrained boundaries, seam tests; T11/T19 before broad feature coverage |
| False design intent from coarse tessellation | Critical | Competing hypotheses, explicit priors, abstention and collision tests |
| Fillet radius identifiable but sharp body not | High | Separate infinite edge recovery from finite support/end recovery; direct boundary alternative |
| Native fillet produces unexpected end patches | High | Isolated end contract, local/global checks, operation-history audit and rollback |
| Silent tolerance inflation yields false validity | High | Entity tolerance cap plus actual gap/distance audits after every repair and export |
| Dependency/ABI breakage | High | Lock compatible OCP/CadQuery/VTK; native smoke matrix; upgrades are benchmarked changes |
| Source quantization exceeds requested accuracy | High | Original-coordinate ULP estimation, explicit unit/precision report, no artificial precision claims |
| Overfitting to kernel-generated corpus | Medium/high | Closed-form and hand-built oracles, holdouts, independently licensed real models, import checks |
| Python scaling/memory blowup | Medium | NumPy/CSR, bounded candidate sets, BVH queries, stage profiling; native extension only after measurement |
| Feature naming instability | High for Phase 5 | Provenance/history mapping and geometric selectors; edit regression suite |
| Excessive scope delays useful output | High | Planar release first; narrow cylinders and isolated fillets; defer scan/freeform/general history |
| Licensing prevents reuse/distribution | Medium | Pin/audit specific components and wheels early; original implementation of published algorithms where appropriate |

Planning estimate, not a delivery commitment: an experienced geometry developer may need roughly 1–2 weeks for foundation spikes, 4–8 for a robust planar MVP, 6–12 for the cylinder/topology stage, and 8–16+ for constrained native feature/fillet reconstruction. GUI and parametric export each add substantial work and can overlap only where contracts are stable. General interacting blends can exceed all of these estimates. Use spike outcomes and measured task throughput to revise estimates.

## 17. Documentation and release definition

README must include objective, output levels, supported/unsupported model families, installation with tested versions, units, a minimal CLI example, an architecture diagram, actual generated before/after screenshots, measured benchmark tables, interpretation of mesh versus CAD deviation, and the known ambiguity/failure policy.

Publish algorithm assumptions and formulas; document all tolerance defaults and their effects; describe artifact/recipe schemas and diagnostic codes. Include a reproducible benchmark command and machine/lock metadata. Show at least one honest rejected/ambiguous example alongside successful compact results.

**Release success:** supported mechanical components become compact analytical solids within declared geometric budgets, and supported feature histories survive real parameter edits. A large faceted STEP file, a kernel-valid but dimensionally wrong solid, or an attractive unvalidated preview does not meet that definition.
