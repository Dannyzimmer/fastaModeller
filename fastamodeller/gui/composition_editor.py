"""Dynamic composition editor for DNA, RNA and protein alphabets."""

from __future__ import annotations

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtWidgets import (
    QAbstractItemView,
    QDoubleSpinBox,
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from ..config.alphabets import SequenceType


class CompositionEditor(QWidget):
    """A table of residue weights whose rows depend on the sequence type."""

    changed = pyqtSignal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._sequence_type: SequenceType | None = None
        self._spins: dict[str, QDoubleSpinBox] = {}
        self._loading = False

        self.table = QTableWidget(self)
        self.table.setColumnCount(2)
        self.table.setHorizontalHeaderLabels(["Symbol", "Weight"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.ResizeToContents
        )
        self.table.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.Stretch
        )
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)

        from PyQt6.QtWidgets import QVBoxLayout

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.table)

    @property
    def sequence_type(self) -> SequenceType | None:
        return self._sequence_type

    def set_sequence_type(self, sequence_type: SequenceType) -> None:
        if self._sequence_type is sequence_type:
            return
        self._sequence_type = sequence_type
        self._rebuild()

    def _rebuild(self) -> None:
        assert self._sequence_type is not None
        self._loading = True
        self._spins.clear()
        symbols = self._sequence_type.sorted_symbols(self._sequence_type.allowed)
        self.table.setRowCount(len(symbols))
        for row, symbol in enumerate(symbols):
            item = QTableWidgetItem(symbol)
            item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
            self.table.setItem(row, 0, item)
            spin = QDoubleSpinBox()
            spin.setDecimals(4)
            spin.setRange(0.0, 1.0)
            spin.setSingleStep(0.01)
            spin.valueChanged.connect(self._on_value_changed)
            self.table.setCellWidget(row, 1, spin)
            self._spins[symbol] = spin
        self._loading = False

    def set_composition(self, weights: dict[str, float]) -> None:
        if self._sequence_type is None:
            return
        self._loading = True
        for symbol, spin in self._spins.items():
            spin.setValue(float(weights.get(symbol, 0.0)))
        self._loading = False

    def weights(self) -> dict[str, float]:
        return {
            symbol: spin.value()
            for symbol, spin in self._spins.items()
            if spin.value() > 0
        }

    def _on_value_changed(self) -> None:
        if not self._loading:
            self.changed.emit()
