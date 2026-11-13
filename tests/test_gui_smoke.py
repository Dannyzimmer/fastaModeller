import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

pytest.importorskip("PyQt6")

from PyQt6.QtWidgets import QApplication  # noqa: E402

from fastamodeller.config.loader import ConfigLoader  # noqa: E402
from fastamodeller.gui.main_window import FastaModellerMainWindow  # noqa: E402


@pytest.fixture(scope="module")
def app():
    application = QApplication.instance() or QApplication([])
    yield application


def test_window_builds_valid_dna_config(app):
    window = FastaModellerMainWindow()
    window.lineEdit_base_id.setText("TEST")
    window.add_new_sequence()
    config = ConfigLoader(window.build_config()).load()
    assert config.molecule == "dna"
    assert config.sequences[0].base_id == "TEST"
    window.close()


def test_window_switches_to_protein(app):
    window = FastaModellerMainWindow()
    window.molecule_combo.setCurrentIndex(2)
    assert window.current_sequence_type().name == "protein"
    assert len(window.composition_editor.weights()) == 20
    window.close()


def test_window_imports_molecule_and_proportions(app):
    window = FastaModellerMainWindow()
    window.load_config_into_gui(
        {
            "molecule": "protein",
            "id_padding": 3,
            "seq_wrap": 60,
            "seed": 0,
            "sequences": [
                {
                    "base_id": "P",
                    "generate": 1,
                    "min_len": 10,
                    "max_len": 20,
                    "proportion": {"A": 1, "C": 1},
                    "repeats": [],
                    "inserts": [],
                }
            ],
        }
    )
    assert window.current_sequence_type().name == "protein"
    assert window.sequences_data["P"]["proportion"] == {"A": 1, "C": 1}
    assert window.lineEdit_seed.text() == "0"
    window.close()
