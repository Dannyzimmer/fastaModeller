"""GUI entry point."""

from __future__ import annotations

import sys

from PyQt6.QtWidgets import QApplication

from .main_window import FastaModellerMainWindow


def main() -> int:
    app = QApplication(sys.argv)
    app.setApplicationName("fastaModeller")
    app.setStyle("Fusion")
    window = FastaModellerMainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
