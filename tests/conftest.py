import json

import pytest

from fastamodeller.config.loader import ConfigLoader


def base_config(**overrides):
    config = {
        "molecule": "dna",
        "id_padding": 4,
        "seq_wrap": 70,
        "seed": 42,
        "sequences": [
            {
                "base_id": "TEST",
                "generate": 2,
                "min_len": 20,
                "max_len": 40,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
                "repeats": [],
                "inserts": [],
            }
        ],
    }
    config.update(overrides)
    return config


@pytest.fixture
def config_factory():
    return base_config


@pytest.fixture
def load_config():
    def _load(config):
        return ConfigLoader(config).load()

    return _load


@pytest.fixture
def write_config(tmp_path):
    def _write(config, name="config.json"):
        path = tmp_path / name
        path.write_text(json.dumps(config), encoding="utf-8")
        return path

    return _write
