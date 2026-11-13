"""Background generation worker."""

from __future__ import annotations

from pathlib import Path

from PyQt6.QtCore import QThread, pyqtSignal

from ..config.models import Config
from ..generation.service import generate_to_files


class GenerationWorker(QThread):
    """Run generation outside the GUI thread."""

    succeeded = pyqtSignal(object)
    failed = pyqtSignal(str)
    progress_changed = pyqtSignal(int, int)

    def __init__(
        self,
        config: Config,
        *,
        fasta_path: Path | None,
        report_path: Path | None,
        config_path: Path | None,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self._config = config
        self._fasta_path = fasta_path
        self._report_path = report_path
        self._config_path = config_path

    def run(self) -> None:
        try:
            result = generate_to_files(
                self._config,
                fasta_path=self._fasta_path,
                report_path=self._report_path,
                config_path=self._config_path,
                progress=lambda done, total: self.progress_changed.emit(done, total),
            )
        except Exception as exc:  # noqa: BLE001 - reported to the GUI
            self.failed.emit(str(exc))
            return
        self.succeeded.emit(result)
