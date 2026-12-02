"""Desktop visual front end for the verified CLI reconstruction pipeline."""

from __future__ import annotations

import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np


def _require_gui() -> None:
    try:
        import PySide6  # noqa: F401
        import pyvista  # noqa: F401
        import pyvistaqt  # noqa: F401
    except ImportError as exc:
        raise RuntimeError("GUI dependencies missing: uv sync --locked --extra gui") from exc


_require_gui()

import pyvista as pv
from PySide6.QtCore import QProcess, Qt
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSlider,
    QSpinBox,
    QSplitter,
    QVBoxLayout,
    QWidget,
)
from pyvistaqt import QtInteractor

from fastcad.kernel import read_step
from fastcad.validation import tessellate


def _polydata(vertices: np.ndarray, triangles: np.ndarray) -> pv.PolyData:
    faces = np.column_stack((np.full(len(triangles), 3), triangles)).astype(np.int64)
    return pv.PolyData(vertices, faces.ravel())


class MainWindow(QMainWindow):
    """STL viewing, labeled regions, STEP comparison and subprocess-backed rebuilds."""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("FastCAD · STL to analytical CAD")
        self.resize(1250, 760)
        self.source: Path | None = None
        self.output: Path | None = None
        self._workdir = tempfile.TemporaryDirectory(prefix="fastcad-gui-")
        self._process: QProcess | None = None
        self._mesh: pv.PolyData | None = None
        self._source_vertices: np.ndarray | None = None
        self._source_triangles: np.ndarray | None = None
        self._labels: np.ndarray | None = None
        self._cancelled = False
        self._recipe: Path | None = None

        central = QWidget(self)
        self.setCentralWidget(central)
        layout = QHBoxLayout(central)
        sidebar = QWidget(self)
        sidebar.setMaximumWidth(320)
        controls = QVBoxLayout(sidebar)
        form = QFormLayout()
        self.path_label = QLabel("No STL loaded")
        self.path_label.setWordWrap(True)
        form.addRow("Input", self.path_label)
        self.units = QComboBox()
        self.units.addItems(["mm", "cm", "m", "in"])
        form.addRow("STL units", self.units)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setDecimals(5)
        self.tolerance.setRange(0.00001, 100.0)
        self.tolerance.setValue(0.01)
        self.tolerance.setSuffix(" mm")
        form.addRow("Max deviation", self.tolerance)
        self.family = QComboBox()
        self.family.addItems(["Planar polyhedron", "CAD-origin capped cylinder",
                              "Organic fast · faceted STEP",
                              "Organic print check · try sphere"])
        form.addRow("Geometry assumption", self.family)
        self.organic_detail = QSlider(Qt.Orientation.Horizontal)
        self.organic_detail.setRange(0, 100)
        self.organic_detail.setValue(44)
        self.organic_detail.setEnabled(False)
        form.addRow("Organic detail", self.organic_detail)
        self.face_budget = QSpinBox()
        self.face_budget.setRange(1500, 250000)
        self.face_budget.setSingleStep(500)
        self.face_budget.setValue(6000)
        self.face_budget.setEnabled(False)
        form.addRow("Max CAD faces", self.face_budget)
        self.face_slider = QSlider(Qt.Orientation.Horizontal)
        self.face_slider.setRange(0, 100)
        self.face_slider.setEnabled(False)
        form.addRow("Face budget", self.face_slider)
        self.layer_height = QDoubleSpinBox()
        self.layer_height.setDecimals(3)
        self.layer_height.setRange(0.01, 10)
        self.layer_height.setValue(0.2)
        self.layer_height.setSuffix(" mm")
        self.layer_height.setEnabled(False)
        form.addRow("Layer height", self.layer_height)
        self.xy_tolerance = QDoubleSpinBox()
        self.xy_tolerance.setDecimals(3)
        self.xy_tolerance.setRange(0.001, 100)
        self.xy_tolerance.setValue(0.5)
        self.xy_tolerance.setSuffix(" mm")
        self.xy_tolerance.setEnabled(False)
        form.addRow("Outline tolerance", self.xy_tolerance)
        self.print_axis = QComboBox()
        self.print_axis.addItems(["z", "x", "y"])
        self.print_axis.setEnabled(False)
        form.addRow("Print axis", self.print_axis)
        self.min_island = QDoubleSpinBox()
        self.min_island.setDecimals(3)
        self.min_island.setRange(0, 10)
        self.min_island.setValue(0.4)
        self.min_island.setSuffix(" mm")
        self.min_island.setToolTip("Ignore disconnected section islands smaller than this "
                                   "in both planar directions. Set 0 to retain all.")
        self.min_island.setEnabled(False)
        form.addRow("Ignore tiny islands", self.min_island)
        self.radius = QDoubleSpinBox()
        self.radius.setRange(0.00001, 1e6)
        self.radius.setDecimals(5)
        self.radius.setSuffix(" mm")
        self.radius.setEnabled(False)
        form.addRow("Bore / cylinder radius", self.radius)
        controls.addLayout(form)
        self.open_button = QPushButton("Open STL…")
        self.segment_button = QPushButton("Analyze planar regions")
        self.preflight_button = QPushButton("Preview face budget · no STEP")
        self.preflight_button.setEnabled(False)
        self.rebuild_button = QPushButton("Reconstruct and export STEP…")
        self.replay_button = QPushButton("Apply edited radius to new STEP…")
        self.replay_button.setEnabled(False)
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.setEnabled(False)
        self.project_save = QPushButton("Save project settings…")
        self.project_open = QPushButton("Open project settings…")
        self.display_mode = QComboBox()
        self.display_mode.addItems(["Original mesh", "Planar regions"])
        controls.addWidget(self.open_button)
        controls.addWidget(self.display_mode)
        controls.addWidget(self.segment_button)
        controls.addWidget(self.preflight_button)
        controls.addWidget(self.rebuild_button)
        controls.addWidget(self.replay_button)
        controls.addWidget(self.cancel_button)
        controls.addWidget(self.project_save)
        controls.addWidget(self.project_open)
        self.status = QLabel("Ready · choose a geometry family")
        self.status.setWordWrap(True)
        controls.addWidget(self.status)
        self.log = QPlainTextEdit(self)
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(500)
        controls.addWidget(self.log, stretch=1)
        layout.addWidget(sidebar)

        views = QSplitter(Qt.Orientation.Horizontal, self)
        self.original_view = QtInteractor(views)
        self.cad_view = QtInteractor(views)
        views.addWidget(self.original_view)
        views.addWidget(self.cad_view)
        for view in (self.original_view, self.cad_view):
            view.set_background("#252a36")
            view.add_axes()
        self.cad_view.camera = self.original_view.camera
        self.original_view.add_text("Source STL", font_size=10)
        self.cad_view.add_text("Reconstructed STEP", font_size=10)
        layout.addWidget(views, stretch=1)

        self.open_button.clicked.connect(self.choose_stl)
        self.segment_button.clicked.connect(lambda: self._start("segment"))
        self.preflight_button.clicked.connect(lambda: self._start("organic-preflight"))
        self.rebuild_button.clicked.connect(lambda: self._start("reconstruct"))
        self.replay_button.clicked.connect(lambda: self._start("replay"))
        self.cancel_button.clicked.connect(self.cancel)
        self.display_mode.currentIndexChanged.connect(self._draw_original)
        self.units.currentIndexChanged.connect(self._update_scaled_mesh)
        self.family.currentIndexChanged.connect(self._family_changed)
        self.organic_detail.valueChanged.connect(
            lambda value: self.tolerance.setValue(round(0.5 - 0.0045 * value, 5)))
        self.face_slider.valueChanged.connect(self._face_slider_changed)
        self.face_budget.valueChanged.connect(self._face_budget_changed)
        self._face_budget_changed(self.face_budget.value())
        self.project_save.clicked.connect(self.save_project)
        self.project_open.clicked.connect(self.open_project)

    def choose_stl(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open STL", "", "STL files (*.stl)")
        if path:
            self.load_stl(Path(path))

    def load_stl(self, path: Path) -> None:
        try:
            if path.suffix.lower() != ".stl" or not path.is_file():
                raise ValueError("Select an existing STL file")
            mesh = pv.read(path)
            if not isinstance(mesh, pv.PolyData) or not mesh.n_cells or not mesh.is_all_triangles:
                raise ValueError("Not a non-empty STL mesh")
            # VTK's STL reader indexes coincident vertices; the old unprocessed
            # trimesh path retained three duplicate vertices per triangle.
            vertices = np.asarray(mesh.points).copy()
            triangles = np.asarray(mesh.faces).reshape(-1, 4)[:, 1:].copy()
        except (OSError, ValueError) as exc:
            self.status.setText(f"STL import failed: {exc}")
            return
        self.source = path.resolve()
        self.output = None
        self._source_vertices = vertices
        self._source_triangles = triangles
        self.face_budget.setMaximum(max(1500, min(250000, mesh.n_cells)))
        self._face_budget_changed(self.face_budget.value())
        self.preflight_button.setEnabled(self.family.currentIndex() >= 2)
        self._labels = None
        self._recipe = None
        self.replay_button.setEnabled(False)
        self.radius.setEnabled(False)
        self.path_label.setText(str(self.source))
        self._update_scaled_mesh()
        self.cad_view.clear()
        self.cad_view.add_axes()
        self.cad_view.add_text("Reconstructed STEP", font_size=10)
        self.status.setText(f"Loaded {mesh.n_cells:,} triangles. Set STL units before analysis.")

    def _update_scaled_mesh(self) -> None:
        if self._source_vertices is None or self._source_triangles is None:
            return
        scale = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "in": 25.4}[self.units.currentText()]
        self._mesh = _polydata(self._source_vertices * scale, self._source_triangles)
        self._labels = None
        self._draw_original()

    def _family_changed(self, index: int) -> None:
        self.organic_detail.setEnabled(index >= 2)
        self.face_budget.setEnabled(index >= 2)
        self.face_slider.setEnabled(index >= 2)
        self.preflight_button.setEnabled(index >= 2 and self.source is not None)
        self.segment_button.setEnabled(index < 2)
        for control in (self.layer_height, self.xy_tolerance, self.print_axis, self.min_island):
            control.setEnabled(index == 3)
        if index >= 2 and self.tolerance.value() <= 0.01:
            self.tolerance.setValue(0.3)

    def _face_slider_changed(self, value: int) -> None:
        maximum = self.face_budget.maximum()
        estimate = round(1500 * (maximum / 1500) ** (value / 100))
        self.face_budget.blockSignals(True)
        self.face_budget.setValue(min(maximum, estimate))
        self.face_budget.blockSignals(False)

    def _face_budget_changed(self, value: int) -> None:
        maximum = self.face_budget.maximum()
        position = (round(100 * math.log(value / 1500) / math.log(maximum / 1500))
                    if maximum > 1500 else 0)
        self.face_slider.blockSignals(True)
        self.face_slider.setValue(position)
        self.face_slider.blockSignals(False)

    def _draw_original(self) -> None:
        if self._mesh is None:
            return
        self.original_view.clear()
        self.original_view.add_axes()
        self.original_view.add_text("Source STL", font_size=10)
        if self.display_mode.currentIndex() == 1 and self._labels is not None:
            model = self._mesh.copy()
            model.cell_data["region"] = self._labels
            self.original_view.add_mesh(model, scalars="region", preference="cell",
                                        cmap="glasbey", show_edges=False)
        else:
            self.original_view.add_mesh(self._mesh, color="#63aef5", show_edges=False)
        self.original_view.reset_camera()

    def _start(self, operation: str) -> None:
        if self.source is None or self._process is not None:
            self.status.setText("Load an STL first, or wait for the current task.")
            return
        if operation == "reconstruct" and self.family.currentIndex() >= 2:
            operation = "organic"
        if operation == "organic-preflight" and self.family.currentIndex() < 2:
            self.status.setText("Choose an organic mode before previewing a face budget.")
            return
        args = ["-m", "fastcad.cli", operation]
        if operation == "replay":
            if self._recipe is None or not self._recipe.is_file():
                self.status.setText("No editable cylinder or bore recipe available.")
                return
            args.extend([str(self._recipe), "--radius", str(self.radius.value())])
        else:
            args.extend([str(self.source), "--units", self.units.currentText(),
                         "--max-deviation", str(self.tolerance.value())])
            if operation not in ("organic", "organic-preflight"):
                args.extend(["--artifacts", self._workdir.name])
        if operation == "organic-preflight":
            preview = Path(self._workdir.name) / "candidate.vtp"
            preview.unlink(missing_ok=True)
            args.extend(["--faces", str(self.face_budget.value()), "--preview", str(preview)])
        if operation in ("reconstruct", "replay", "organic"):
            target, _ = QFileDialog.getSaveFileName(self, "Export STEP", str(
                self.source.with_suffix(".edited.step" if operation == "replay" else
                                        ".reconstructed.step")), "STEP files (*.step *.stp)")
            if not target:
                return
            self.output = Path(target)
            if operation == "organic":
                if self.face_budget.value() > 20000 and QMessageBox.question(
                    self, "Large STEP output", "More than 20,000 triangular CAD faces can "
                    "be slow to write and difficult to edit. Continue?"
                ) != QMessageBox.StandardButton.Yes:
                    return
                args.extend(["--max-faces", str(self.face_budget.value())])
                self._recipe = None
                self.replay_button.setEnabled(False)
                self.radius.setEnabled(False)
                if self.family.currentIndex() == 3:
                    args.extend(["--try-primitives", "--layer-height",
                                 str(self.layer_height.value()), "--xy-tolerance",
                                 str(self.xy_tolerance.value()), "--print-axis",
                                 self.print_axis.currentText(), "--min-print-island",
                                 str(self.min_island.value())])
            elif operation == "reconstruct":
                if self.family.currentIndex() == 1:
                    self._recipe = Path(self._workdir.name) / "recipe.json"
                    self._recipe.unlink(missing_ok=True)
                    self.replay_button.setEnabled(False)
                    self.radius.setEnabled(False)
                    args.extend(["--model-family", "analytic", "--intent", "cad-origin",
                                 "--recipe-out", str(self._recipe)])
                else:
                    self._recipe = None
                    self.replay_button.setEnabled(False)
                    self.radius.setEnabled(False)
                    args.extend(["--model-family", "polyhedral"])
            args.extend(["--output", str(self.output)])
        process = QProcess(self)
        self._cancelled = False
        process.setProgram(sys.executable)
        process.setArguments(args)
        process.setProcessChannelMode(QProcess.ProcessChannelMode.SeparateChannels)
        process.finished.connect(self._finished)
        process.errorOccurred.connect(self._process_error)
        self._process = process
        self.cancel_button.setEnabled(True)
        self.rebuild_button.setEnabled(False)
        self.segment_button.setEnabled(False)
        self.preflight_button.setEnabled(False)
        self.status.setText(f"Running {operation}…")
        process.start()

    def _process_error(self, error: QProcess.ProcessError) -> None:
        self.log.appendPlainText(f"Worker error: {error.name}")

    def _finished(self, exit_code: int, _exit_status: QProcess.ExitStatus) -> None:
        process = self._process
        if process is None:
            return
        output = bytes(process.readAllStandardOutput()).decode(errors="replace")
        errors = bytes(process.readAllStandardError()).decode(errors="replace")
        self._process = None
        process.deleteLater()
        self.cancel_button.setEnabled(False)
        self.rebuild_button.setEnabled(True)
        self.segment_button.setEnabled(self.family.currentIndex() < 2)
        self.preflight_button.setEnabled(self.family.currentIndex() >= 2)
        if self._cancelled:
            self.status.setText("Cancelled; no reconstruction was accepted.")
            return
        if errors.strip():
            self.log.appendPlainText(errors.strip())
        try:
            report = json.loads(output.strip().splitlines()[-1])
        except (IndexError, ValueError):
            self.status.setText(f"Worker exited {exit_code} without a valid report")
            return
        self.log.appendPlainText(json.dumps(report, indent=2))
        if exit_code or report.get("status") != "success":
            diagnostics = report.get("diagnostics", ["worker failed"])
            message = ", ".join(str(item) for item in diagnostics)
            self.status.setText("Failed: " + message)
            return
        if report.get("output_level") == "mesh_preflight":
            try:
                preview = pv.read(report["preview"])
                self.cad_view.clear()
                self.cad_view.add_axes()
                self.cad_view.add_text("Mesh preview · NOT STEP", font_size=10)
                self.cad_view.add_mesh(preview, color="#edb966")
                self.cad_view.reset_camera()
            except (OSError, ValueError, RuntimeError) as exc:
                self.log.appendPlainText(f"Mesh preview failed: {exc}")
            error = report.get("observed_vertex_surface_error_mm")
            distance = f" · sampled error {error:.3f} mm" if isinstance(error, (int, float)) else ""
            fallback = " · " + report["fallback_error"] if report.get("fallback_error") else ""
            status = report["candidate_status"]
            meaning = {"eligible_for_step": "mesh checks pass; STEP not yet validated",
                       "deviation_exceeded": "sampled deviation exceeds tolerance",
                       "budget_unmet": "topology retained, but face ceiling exceeded",
                       "topology_changed": "topology changed; export rejected"}.get(status, status)
            self.status.setText(f"Mesh preview: {report['requested_faces']:,} requested → "
                                f"{report['faces']:,} achieved · {meaning}{distance}{fallback}")
            return
        artifact = Path(self._workdir.name) / "segmentation.npz"
        if artifact.is_file() and self._mesh is not None:
            with np.load(artifact, allow_pickle=False) as arrays:
                # STL reader and CLI both preserve triangle order, but only display
                # color labels if the array exactly matches the viewed mesh.
                labels = arrays["labels"]
                if len(labels) == self._mesh.n_cells:
                    self._labels = labels
            self._draw_original()
        if report.get("output_level") in ("analytical_boundary", "parametric_recipe",
                                          "faceted_boundary") and self.output is not None:
            try:
                cad = tessellate(read_step(self.output), min(self.tolerance.value() / 10, 0.01))
                actor = _polydata(np.asarray(cad.vertices), np.asarray(cad.faces))
                self.cad_view.clear()
                self.cad_view.add_axes()
                self.cad_view.add_text("Reconstructed STEP", font_size=10)
                self.cad_view.add_mesh(actor, color="#edb966")
                self.cad_view.reset_camera()
            except (OSError, ValueError, RuntimeError) as exc:
                self.log.appendPlainText(f"STEP viewer import failed: {exc}")
                self.status.setText("STEP exported, but preview failed")
                return
            radius_value = report.get("cylinder_radius_mm", report.get("radius_mm"))
            detail = f" · R={radius_value:.4f} mm" if isinstance(radius_value, (int, float)) else ""
            if self._recipe is not None and self._recipe.is_file():
                if "cylinder_radius_mm" in report:
                    self.radius.setValue(float(report["cylinder_radius_mm"]))
                self.radius.setEnabled(True)
                self.replay_button.setEnabled(True)
            if report.get("output_level") == "faceted_boundary":
                detail = (f" · sampled vertex error "
                          f"{report['observed_vertex_surface_error_mm']:.3f} mm · faceted"
                          f" · {report['requested_faces']:,} requested")
            if report.get("primitives_used"):
                detail += " · primitive: " + ", ".join(report["primitives_used"])
            if report.get("print_validation"):
                detail += (" · sampled print outline "
                           f"{report['print_validation']['observed_max_outline_error_mm']:.3f} mm")
            self.status.setText(f"Validated STEP: {report['faces']} CAD faces · "
                                f"{report['solids']} solid(s){detail}")
        else:
            self.status.setText(f"Analyzed {report['planar_regions']} planar regions")

    def cancel(self) -> None:
        if self._process is not None:
            self._cancelled = True
            self._process.kill()
            self.status.setText("Cancelling worker…")

    def save_project(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save settings", "", "JSON (*.json)")
        if path:
            Path(path).write_text(json.dumps({"schema": 1, "source": str(self.source) if self.source
                                             else None, "units": self.units.currentText(),
                                              "max_deviation_mm": self.tolerance.value(),
                                              "family": self.family.currentIndex(),
                                              "max_faces": self.face_budget.value(),
                                              "layer_height_mm": self.layer_height.value(),
                                              "xy_tolerance_mm": self.xy_tolerance.value(),
                                              "print_axis": self.print_axis.currentText(),
                                              "min_print_island_mm": self.min_island.value(),
                                              "recipe": json.loads(self._recipe.read_text())
                                             if self._recipe and self._recipe.is_file() else None}, indent=2))

    def open_project(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open settings", "", "JSON (*.json)")
        if not path:
            return
        try:
            data = json.loads(Path(path).read_text())
            if data["schema"] != 1 or data["units"] not in ("mm", "cm", "m", "in"):
                raise ValueError("Unsupported project schema or units")
            self.units.setCurrentText(data["units"])
            self.family.setCurrentIndex(int(data.get("family", 0)))
            self.tolerance.setValue(float(data["max_deviation_mm"]))
            self.layer_height.setValue(float(data.get("layer_height_mm", 0.2)))
            self.xy_tolerance.setValue(float(data.get("xy_tolerance_mm", 0.5)))
            self.print_axis.setCurrentText(data.get("print_axis", "z"))
            self.min_island.setValue(float(data.get("min_print_island_mm", 0.4)))
            if data["source"]:
                self.load_stl(Path(data["source"]))
            self.face_budget.setValue(int(data.get("max_faces", 6000)))
            if data.get("recipe"):
                self._recipe = Path(self._workdir.name) / "recipe.json"
                self._recipe.write_text(json.dumps(data["recipe"]))
                self.radius.setValue(float(data["recipe"]["radius_mm"]))
                self.radius.setEnabled(True)
                self.replay_button.setEnabled(True)
        except (OSError, KeyError, TypeError, ValueError) as exc:
            QMessageBox.warning(self, "Invalid project", str(exc))

    def closeEvent(self, event: object) -> None:
        if self._process is not None:
            self._process.kill()
            self._process.waitForFinished(3000)
        self.original_view.close()
        self.cad_view.close()
        self._workdir.cleanup()
        super().closeEvent(event)


def main() -> int:
    app = QApplication.instance() or QApplication(sys.argv)
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
