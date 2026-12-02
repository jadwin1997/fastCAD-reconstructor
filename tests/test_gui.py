"""Headless GUI controller smoke test; OpenGL pixels require a display test."""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest
import trimesh


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_import_and_segment_worker(tmp_path: Path):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "source.stl"
    trimesh.creation.box(extents=(3, 5, 7)).export(source)
    window.load_stl(source)
    assert window._mesh is not None and window._mesh.n_cells == 12
    window._start("segment")
    assert window._process is not None
    event_loop = QEventLoop()
    window._process.finished.connect(event_loop.quit)
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(event_loop.quit)
    timeout.start(15000)
    event_loop.exec()
    assert timeout.isActive(), "Subprocess did not finish within 15 seconds"
    assert window._labels is not None and len(window._labels) == 12
    assert "6 planar regions" in window.status.text()
    window.close()
    app.quit()


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_reconstruct_worker_exports_step(tmp_path: Path, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow
    from fastcad.kernel import properties, read_step

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "source.stl"
    output = tmp_path / "result.step"
    trimesh.creation.box(extents=(3, 5, 7)).export(source)
    window.load_stl(source)
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(output), "STEP"))
    window._start("reconstruct")
    assert window._process is not None
    loop = QEventLoop()
    window._process.finished.connect(loop.quit)
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(loop.quit)
    timeout.start(15000)
    loop.exec()
    assert timeout.isActive(), "Reconstruction worker timed out"
    assert output.is_file(), window.log.toPlainText()
    assert properties(read_step(output))["faces"] == 6
    assert "Validated STEP" in window.status.text()
    window.close()
    app.quit()


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_analytic_cylinder_path(tmp_path: Path, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow
    from fastcad.kernel import properties, read_step

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "cylinder.stl"
    output = tmp_path / "cylinder.step"
    trimesh.creation.cylinder(radius=4, height=12, sections=128).export(source)
    window.load_stl(source)
    window.family.setCurrentIndex(1)
    window.tolerance.setValue(0.02)
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(output), "STEP"))
    window._start("reconstruct")
    assert window._process is not None
    loop = QEventLoop()
    window._process.finished.connect(loop.quit)
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(loop.quit)
    timeout.start(20000)
    loop.exec()
    assert timeout.isActive(), "Cylinder reconstruction worker timed out"
    assert output.exists(), window.log.toPlainText()
    assert properties(read_step(output))["faces"] == 3
    assert "R=4.0000 mm" in window.status.text()
    assert window.replay_button.isEnabled()
    edited = tmp_path / "edited.step"
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(edited), "STEP"))
    window.radius.setValue(4.4)
    window._start("replay")
    assert window._process is not None
    second_loop = QEventLoop()
    window._process.finished.connect(second_loop.quit)
    second_timeout = QTimer()
    second_timeout.setSingleShot(True)
    second_timeout.timeout.connect(second_loop.quit)
    second_timeout.start(20000)
    second_loop.exec()
    assert second_timeout.isActive(), "Recipe replay worker timed out"
    assert edited.exists(), window.log.toPlainText()
    assert "R=4.4000 mm" in window.status.text()
    window.close()
    app.quit()


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_organic_export(tmp_path: Path, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow
    from fastcad.kernel import properties, read_step

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "organic.stl"
    output = tmp_path / "organic.step"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    window.load_stl(source)
    window.family.setCurrentIndex(2)
    assert window.organic_detail.isEnabled()
    assert window.face_slider.isEnabled() and window.preflight_button.isEnabled()
    assert window.tolerance.value() == 0.3
    window.face_budget.setValue(1500)
    assert window.face_slider.value() == 0
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(output), "STEP"))
    window._start("reconstruct")
    assert window._process is not None
    loop = QEventLoop()
    window._process.finished.connect(loop.quit)
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(loop.quit)
    timeout.start(20000)
    loop.exec()
    assert timeout.isActive(), "Organic worker timed out"
    assert output.is_file(), window.log.toPlainText()
    assert properties(read_step(output))["solids"] == 1
    assert '"requested_faces": 1500' in window.log.toPlainText()
    assert "faceted" in window.status.text()
    window.close()
    app.quit()


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_face_preview_and_failure_without_step(tmp_path: Path, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "organic.stl"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    window.load_stl(source)
    window.family.setCurrentIndex(2)
    window.face_slider.setValue(0)
    assert window.face_budget.value() == 1500

    def finish_worker():
        loop = QEventLoop()
        window._process.finished.connect(loop.quit)
        timeout = QTimer()
        timeout.setSingleShot(True)
        timeout.timeout.connect(loop.quit)
        timeout.start(20000)
        loop.exec()
        assert timeout.isActive(), "Preflight worker timed out"

    window._start("organic-preflight")
    finish_worker()
    assert "1,500 requested → 1,500 achieved" in window.status.text()
    assert "STEP not yet validated" in window.status.text()
    assert not list(tmp_path.glob("*.step"))

    window.tolerance.setValue(0.00001)
    window._start("organic-preflight")
    finish_worker()
    assert "sampled deviation exceeds tolerance" in window.status.text()
    assert not list(tmp_path.glob("*.step"))

    open_mesh = trimesh.creation.icosphere(subdivisions=2, radius=5)
    open_mesh.update_faces(np.arange(len(open_mesh.faces) - 1))
    broken = tmp_path / "open.stl"
    open_mesh.export(broken)
    window.load_stl(broken)
    window._start("organic-preflight")
    finish_worker()
    assert "ORGANIC_TOPOLOGY" in window.status.text()
    assert not list(tmp_path.glob("*.step"))

    settings = tmp_path / "settings.json"
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(settings), "JSON"))
    window.save_project()
    assert json.loads(settings.read_text())["max_faces"] == 1500
    window.close()
    app.quit()


@pytest.mark.skipif(os.environ.get("QT_QPA_PLATFORM") != "offscreen",
                    reason="Run GUI controller tests with QT_QPA_PLATFORM=offscreen")
def test_gui_print_settings_and_primitive_worker(tmp_path: Path, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from fastcad.gui import MainWindow
    from fastcad.kernel import properties, read_step

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    source = tmp_path / "round.stl"
    output = tmp_path / "round.step"
    trimesh.creation.icosphere(subdivisions=4, radius=5).export(source)
    window.load_stl(source)
    window.family.setCurrentIndex(3)
    assert window.layer_height.isEnabled()
    assert window.xy_tolerance.isEnabled()
    assert window.tolerance.value() == 0.3
    monkeypatch.setattr("fastcad.gui.QFileDialog.getSaveFileName",
                        lambda *args, **kwargs: (str(output), "STEP"))
    window._start("reconstruct")
    assert window._process is not None
    loop = QEventLoop()
    window._process.finished.connect(loop.quit)
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(loop.quit)
    timeout.start(20000)
    loop.exec()
    assert timeout.isActive(), "Print-aware worker timed out"
    assert output.is_file(), window.log.toPlainText()
    assert properties(read_step(output))["faces"] == 1
    assert "primitive: sphere" in window.status.text()
    assert "print outline" in window.status.text()
    window.close()
    app.quit()
