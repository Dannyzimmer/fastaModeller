"""GUI dialogs."""

from __future__ import annotations

from pathlib import Path

from PyQt6 import uic
from PyQt6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

_UI_DIRECTORY = Path(__file__).parent / "ui"


class InsertFormDialog(QDialog):
    """Convenient dialog for entering long insert sequences."""

    def __init__(self, initial_text: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Insert Sequence")
        self.setModal(True)
        self.resize(500, 300)

        layout = QVBoxLayout()
        layout.addWidget(QLabel("Insert sequence (line breaks will be removed):"))
        self.text_edit = QPlainTextEdit()
        self.text_edit.setPlainText(initial_text)
        layout.addWidget(self.text_edit)

        button_layout = QHBoxLayout()
        self.accept_button = QPushButton("Accept")
        self.cancel_button = QPushButton("Cancel")
        self.accept_button.clicked.connect(self.accept)
        self.cancel_button.clicked.connect(self.reject)
        button_layout.addWidget(self.accept_button)
        button_layout.addWidget(self.cancel_button)
        layout.addLayout(button_layout)
        self.setLayout(layout)

    def get_text(self) -> str:
        return self.text_edit.toPlainText().replace("\n", "").replace("\r", "")


class AboutDialog(QDialog):
    """About dialog."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        uic.loadUi(str(_UI_DIRECTORY / "about.ui"), self)
