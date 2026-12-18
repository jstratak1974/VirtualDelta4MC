from __future__ import annotations

from pathlib import Path
import json
import os
import sys

from .models import JobConfig
from . import __version__


def main(argv=None) -> int:
    try:
        from PySide6.QtCore import QProcess, QProcessEnvironment
        from PySide6.QtGui import QTextCursor
        from PySide6.QtWidgets import (
            QApplication, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog,
            QFormLayout, QHBoxLayout, QLabel, QLineEdit, QMainWindow,
            QMessageBox, QPushButton, QSpinBox, QTabWidget, QTextEdit,
            QVBoxLayout, QWidget,
        )
    except ImportError as exc:
        raise RuntimeError("PySide6 is required for the GUI: pip install PySide6") from exc

    class PathRow(QWidget):
        def __init__(self, mode="file", filter_text="All files (*)"):
            super().__init__()
            self.mode, self.filter_text = mode, filter_text
            self.edit = QLineEdit()
            button = QPushButton("Browse…")
            button.clicked.connect(self.browse)
            layout = QHBoxLayout(self)
            layout.setContentsMargins(0, 0, 0, 0)
            layout.addWidget(self.edit, 1)
            layout.addWidget(button)

        def browse(self):
            if self.mode == "dir":
                value = QFileDialog.getExistingDirectory(self, "Select directory", self.edit.text() or str(Path.home()))
            else:
                value, _ = QFileDialog.getOpenFileName(self, "Select file", self.edit.text() or str(Path.home()), self.filter_text)
            if value:
                self.edit.setText(value)

        def text(self):
            return self.edit.text().strip()

    class Window(QMainWindow):
        def __init__(self):
            super().__init__()
            self.setWindowTitle(f"VirtualDelta4MC {__version__} — VMAT secondary dose")
            self.resize(1000, 760)
            self.process = None
            tabs = QTabWidget()
            self.setCentralWidget(tabs)
            input_tab = QWidget()
            form = QFormLayout(input_tab)
            self.mode = QComboBox()
            self.mode.addItem("Virtual / physical phantom", "phantom")
            self.mode.addItem("Patient planning CT", "patient")
            self.ct = PathRow("dir")
            self.plan = PathRow("file", "DICOM files (*.dcm);;All files (*)")
            self.structure = PathRow("file", "DICOM files (*.dcm);;All files (*)")
            self.ref = PathRow("file", "DICOM files (*.dcm);;All files (*)")
            self.model = PathRow("file", "YAML files (*.yaml *.yml);;All files (*)")
            self.calibration = PathRow("file", "YAML files (*.yaml *.yml);;All files (*)")
            self.output = PathRow("dir")
            self.confirm_medium = QCheckBox("TPS dose to medium confirmed")
            self.confirm_medium.setToolTip("Use when the TPS RTDOSE omits the dose deposition medium. Check the TPS settings.")
            form.addRow("Calculation geometry", self.mode)
            form.addRow("Virtual phantom CT directory", self.ct)
            form.addRow("VMAT RTPLAN (TPS verification for comparison)", self.plan)
            form.addRow("Phantom RTSTRUCT for a derived plan (optional)", self.structure)
            form.addRow("TPS RTDOSE on phantom", self.ref)
            form.addRow("Commissioned machine model", self.model)
            form.addRow("Patient CT calibration", self.calibration)
            form.addRow("TPS dose convention", self.confirm_medium)
            form.addRow("Output directory", self.output)
            tabs.addTab(input_tab, "Inputs")

            settings_tab = QWidget()
            settings = QFormLayout(settings_tab)
            self.histories = QSpinBox(); self.histories.setRange(1000, 2_000_000_000); self.histories.setValue(10_000_000); self.histories.setSingleStep(1_000_000)
            self.threads = QSpinBox(); self.threads.setRange(1, 128); self.threads.setValue(max(1, min(8, os.cpu_count() or 1)))
            self.dose_pct = QDoubleSpinBox(); self.dose_pct.setRange(0.1, 20); self.dose_pct.setValue(3.0); self.dose_pct.setSuffix(" %")
            self.distance = QDoubleSpinBox(); self.distance.setRange(0.1, 20); self.distance.setValue(2.0); self.distance.setSuffix(" mm")
            self.threshold = QDoubleSpinBox(); self.threshold.setRange(0, 100); self.threshold.setValue(10.0); self.threshold.setSuffix(" %")
            self.local = QCheckBox("Use local dose criterion")
            self.interp = QSpinBox(); self.interp.setRange(1, 10); self.interp.setValue(5)
            self.scale = QLineEdit(); self.scale.setPlaceholderText("blank = machine model or relative normalization")
            self.iso = QLineEdit(); self.iso.setPlaceholderText("optional x, y, z in phantom DICOM LPS mm")
            settings.addRow("Total primary histories", self.histories)
            settings.addRow("Threads", self.threads)
            settings.addRow("Gamma dose criterion", self.dose_pct)
            settings.addRow("Gamma distance criterion", self.distance)
            settings.addRow("Low-dose threshold", self.threshold)
            settings.addRow("Normalization", self.local)
            settings.addRow("Interpolation fraction", self.interp)
            settings.addRow("Absolute raw-dose multiplier", self.scale)
            settings.addRow("Phantom isocentre (LPS mm)", self.iso)
            tabs.addTab(settings_tab, "Calculation")

            def update_mode():
                patient = self.mode.currentData() == "patient"
                form.labelForField(self.ct).setText("Patient planning CT directory" if patient else "Virtual phantom CT directory")
                form.labelForField(self.plan).setText("Original patient RTPLAN" if patient else "VMAT RTPLAN (TPS verification for comparison)")
                form.labelForField(self.structure).setText("Patient RTSTRUCT linked by RTPLAN" if patient else "Phantom RTSTRUCT for a derived plan (optional)")
                form.labelForField(self.ref).setText("TPS total-plan RTDOSE on patient CT" if patient else "TPS RTDOSE on phantom")
                form.setRowVisible(self.calibration, patient)
                form.setRowVisible(self.confirm_medium, patient)
                settings.setRowVisible(self.iso, not patient)
                settings.setRowVisible(self.scale, not patient)

            self.mode.currentIndexChanged.connect(update_mode)
            update_mode()

            run_tab = QWidget()
            run_layout = QVBoxLayout(run_tab)
            caution = QLabel("Research software. Do not use for clinical decisions until the exact linac, energy, MLC, CT-to-material calibration and absolute dose have passed commissioning and end-to-end validation.")
            caution.setWordWrap(True); caution.setStyleSheet("background:#fff3cd;padding:10px;border:1px solid #d39e00")
            run_layout.addWidget(caution)
            buttons = QHBoxLayout()
            self.inspect_button = QPushButton("Inspect RTPLAN")
            self.prepare_button = QPushButton("Validate + prepare")
            self.run_button = QPushButton("Run complete calculation")
            self.stop_button = QPushButton("Stop"); self.stop_button.setEnabled(False)
            for b in (self.inspect_button, self.prepare_button, self.run_button, self.stop_button): buttons.addWidget(b)
            run_layout.addLayout(buttons)
            self.log = QTextEdit(); self.log.setReadOnly(True)
            run_layout.addWidget(self.log, 1)
            tabs.addTab(run_tab, "Run and log")
            self.inspect_button.clicked.connect(lambda: self.launch("inspect"))
            self.prepare_button.clicked.connect(lambda: self.launch("prepare"))
            self.run_button.clicked.connect(lambda: self.launch("run"))
            self.stop_button.clicked.connect(self.stop)

        def config(self) -> JobConfig:
            mode = self.mode.currentData()
            patient = mode == "patient"
            required = {"CT directory": self.ct.text(), "RTPLAN": self.plan.text(), "machine model": self.model.text(), "output directory": self.output.text()}
            if patient:
                required.update({"patient RTSTRUCT": self.structure.text(), "patient CT calibration": self.calibration.text()})
            missing = [k for k, v in required.items() if not v]
            if missing:
                raise ValueError("Missing: " + ", ".join(missing))
            scale_text = "" if patient else self.scale.text().strip()
            iso_text = "" if patient else self.iso.text().strip()
            iso = None
            if iso_text:
                values = [float(x.strip()) for x in iso_text.split(",")]
                if len(values) != 3: raise ValueError("Phantom isocentre must contain x, y, z")
                iso = tuple(values)
            return JobConfig(
                ct_directory=self.ct.text(), rtplan_path=self.plan.text(), output_directory=self.output.text(),
                machine_model_path=self.model.text(), reference_rtdose_path=self.ref.text() or None,
                histories=self.histories.value(), threads=self.threads.value(),
                gamma_dose_percent=self.dose_pct.value(), gamma_distance_mm=self.distance.value(),
                gamma_threshold_percent=self.threshold.value(), gamma_local=self.local.isChecked(),
                interpolation_fraction=self.interp.value(), absolute_scale_override=float(scale_text) if scale_text else None,
                phantom_isocenter_lps_mm=iso,
                phantom_rtstruct_path=(self.structure.text() or None) if not patient else None,
                mode=mode,
                patient_rtstruct_path=self.structure.text() if patient else None,
                ct_calibration_path=self.calibration.text() if patient else None,
                reference_dose_medium="medium" if patient and self.confirm_medium.isChecked() else None,
            )

        def launch(self, action):
            if self.process is not None:
                QMessageBox.warning(self, "Busy", "A calculation is already running.")
                return
            try:
                if action == "inspect":
                    if not self.plan.text(): raise ValueError("Select an RTPLAN")
                    args = ["-m", "virtualdelta4mc.cli", "inspect-plan", self.plan.text()]
                else:
                    cfg = self.config()
                    out = Path(cfg.output_directory); out.mkdir(parents=True, exist_ok=True)
                    config_path = out / "job_config_user.json"; cfg.save(config_path)
                    args = ["-m", "virtualdelta4mc.cli", action, str(config_path)]
            except Exception as exc:
                QMessageBox.critical(self, "Cannot start", str(exc)); return
            self.log.append("$ " + sys.executable + " " + " ".join(args))
            self.process = QProcess(self)
            env = QProcessEnvironment.systemEnvironment()
            self.process.setProcessEnvironment(env)
            self.process.setProcessChannelMode(QProcess.MergedChannels)
            self.process.readyReadStandardOutput.connect(self.read_output)
            self.process.finished.connect(self.finished)
            self.stop_button.setEnabled(True); self.run_button.setEnabled(False)
            self.process.start(sys.executable, args)

        def read_output(self):
            data = bytes(self.process.readAllStandardOutput()).decode(errors="replace")
            self.log.moveCursor(QTextCursor.MoveOperation.End)
            self.log.insertPlainText(data)

        def finished(self, code, status):
            self.read_output(); self.log.append(f"\nProcess finished with exit code {code}.")
            self.process = None; self.stop_button.setEnabled(False); self.run_button.setEnabled(True)

        def stop(self):
            if self.process:
                self.process.terminate()
                if not self.process.waitForFinished(3000): self.process.kill()

    app = QApplication(argv or sys.argv)
    window = Window(); window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())

