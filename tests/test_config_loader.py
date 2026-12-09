import pytest

from fastamodeller.config.alphabets import DNA, PROTEIN, get_sequence_type
from fastamodeller.errors import ConfigError


def test_minimal_config_uses_defaults(load_config):
    config = load_config(
        {
            "sequences": [
                {
                    "base_id": "A",
                    "generate": 1,
                    "min_len": 0,
                    "max_len": 0,
                }
            ]
        }
    )
    assert config.molecule == "dna"
    assert config.id_padding == 4
    assert config.seq_wrap == 70
    assert config.seed is None
    assert config.sequences[0].repeats == ()
    assert config.sequences[0].inserts == ()
    assert config.sequences[0].proportion.symbols == ("A", "C", "G", "T")


def test_sequence_text_is_normalized(load_config):
    config = load_config(
        {
            "sequences": [
                {
                    "base_id": " A ",
                    "generate": 1,
                    "min_len": 1,
                    "max_len": 1,
                    "repeats": [{"likelihood": 1, "pattern": " acg ", "pattern_min_reps": 1, "pattern_max_reps": 1}],
                    "inserts": [
                        {
                            "total": 1,
                            "max_split": 0,
                            "min_split": 0,
                            "ave_gap": 0,
                            "sd_gap": 0,
                            "mutation_rate": 0,
                            "sequence": "a c\ng",
                        }
                    ],
                }
            ]
        }
    )
    assert config.sequences[0].base_id == "A"
    assert config.sequences[0].repeats[0].pattern == "ACG"
    assert config.sequences[0].inserts[0].sequence == "ACG"


@pytest.mark.parametrize("seed", [0, 1, 999])
def test_integer_seeds_are_accepted(load_config, seed):
    config = load_config({"seed": seed, "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]})
    assert config.seed == seed


def test_seed_false_is_none(load_config):
    config = load_config({"seed": False, "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]})
    assert config.seed is None


def test_seed_true_is_rejected(load_config):
    with pytest.raises(ConfigError, match="boolean"):
        load_config({"seed": True, "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]})


def test_duplicate_base_id_is_rejected(load_config):
    with pytest.raises(ConfigError, match="Duplicate"):
        load_config(
            {
                "sequences": [
                    {"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0},
                    {"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0},
                ]
            }
        )


def test_empty_sequences_is_rejected(load_config):
    with pytest.raises(ConfigError, match="at least one"):
        load_config({"sequences": []})


def test_min_len_greater_than_max_len_is_rejected(load_config):
    with pytest.raises(ConfigError, match="min_len"):
        load_config({"sequences": [{"base_id": "A", "generate": 1, "min_len": 10, "max_len": 5}]})


def test_invalid_proportion_symbol_is_rejected(load_config):
    with pytest.raises(ConfigError, match="alphabet"):
        load_config(
            {
                "sequences": [
                    {
                        "base_id": "A",
                        "generate": 1,
                        "min_len": 0,
                        "max_len": 0,
                        "proportion": {"A": 1, "Z": 1},
                    }
                ]
            }
        )


def test_protein_ambiguity_is_allowed(load_config):
    config = load_config(
        {
            "molecule": "protein",
            "sequences": [
                {
                    "base_id": "P",
                    "generate": 1,
                    "min_len": 0,
                    "max_len": 0,
                    "proportion": {"A": 1, "X": 1, "B": 1},
                }
            ],
        }
    )
    assert config.sequence_type == PROTEIN
    assert "X" in config.sequences[0].proportion.symbols


def test_split_larger_than_sequence_is_rejected(load_config):
    with pytest.raises(ConfigError, match="max_split"):
        load_config(
            {
                "sequences": [
                    {
                        "base_id": "A",
                        "generate": 1,
                        "min_len": 0,
                        "max_len": 10,
                        "inserts": [
                            {
                                "total": 1,
                                "min_split": 0,
                                "max_split": 10,
                                "ave_gap": 0,
                                "sd_gap": 0,
                                "mutation_rate": 0,
                                "sequence": "ACGT",
                            }
                        ],
                    }
                ]
            }
        )


def test_invalid_mutation_rate_is_rejected(load_config):
    with pytest.raises(ConfigError, match="lower than 1"):
        load_config(
            {
                "sequences": [
                    {
                        "base_id": "A",
                        "generate": 1,
                        "min_len": 0,
                        "max_len": 10,
                        "inserts": [
                            {
                                "total": 1,
                                "min_split": 0,
                                "max_split": 0,
                                "ave_gap": 0,
                                "sd_gap": 0,
                                "mutation_rate": 1,
                                "sequence": "ACGT",
                            }
                        ],
                    }
                ]
            }
        )


@pytest.mark.parametrize("wrap", [False, 0, None])
def test_disabled_wrap(load_config, wrap):
    config = load_config(
        {"seq_wrap": wrap, "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]}
    )
    assert config.seq_wrap is None


def test_negative_wrap_is_rejected(load_config):
    with pytest.raises(ConfigError, match="seq_wrap"):
        load_config(
            {"seq_wrap": -1, "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]}
        )


def test_unknown_molecule_is_rejected(load_config):
    with pytest.raises(ConfigError, match="Unknown molecule"):
        load_config({"molecule": "lipid", "sequences": [{"base_id": "A", "generate": 1, "min_len": 0, "max_len": 0}]})


def test_to_dict_roundtrip(load_config):
    original = load_config(
        {
            "molecule": "rna",
            "id_padding": 3,
            "seq_wrap": False,
            "seed": 0,
            "sequences": [
                {
                    "base_id": "R",
                    "generate": 1,
                    "min_len": 1,
                    "max_len": 2,
                    "proportion": {"A": 1, "U": 1},
                    "repeats": [{"likelihood": 1, "pattern": "AU", "pattern_min_reps": 1, "pattern_max_reps": 1}],
                    "inserts": [],
                }
            ],
        }
    )
    again = load_config(original.to_dict())
    assert again == original


def test_dna_and_rna_types():
    assert get_sequence_type("DNA") is DNA
    assert get_sequence_type("rna").nucleic

def test_fastq_settings_roundtrip(load_config):
    config = load_config(
        {
            "fastq": {
                "quality": {"mode": "profile", "scores": [40, 39, 38]},
                "read_length": 5,
                "paired_end": True,
                "insert_size": {"min": 10, "max": 20, "mean": 15},
                "pairs_per_sequence": 2,
                "simulate_errors": True,
            },
            "sequences": [
                {"base_id": "A", "generate": 1, "min_len": 1, "max_len": 1}
            ],
        }
    )
    again = load_config(config.to_dict())
    assert again.fastq == config.fastq
