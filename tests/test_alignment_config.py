import pytest

from fastamodeller.alignment import AlignmentConfigLoader
from fastamodeller.errors import ConfigError


def minimal_config(**overrides):
    config = {
        "molecule": "dna",
        "seed": 7,
        "groups": [
            {
                "id": "G1",
                "count": 2,
                "region_len": {"min": 100, "max": 200},
                "identity": 0.95,
                "gap_rate": 0.02,
                "gap_length": {"min": 1, "max": 4, "mean": 2},
                "variable_positions": 0.01,
            }
        ],
    }
    config.update(overrides)
    return config


def test_minimal_config():
    config = AlignmentConfigLoader(minimal_config()).load()
    assert config.molecule == "dna"
    assert config.total_sequences == 2
    assert config.groups[0].group_id == "G1"
    assert config.groups[0].region_len.minimum == 100


def test_generated_genome_config():
    raw = minimal_config(
        genome={
            "source": "generate",
            "sequences": [
                {
                    "base_id": "chr1",
                    "generate": 1,
                    "min_len": 1000,
                    "max_len": 1000,
                }
            ],
        }
    )
    config = AlignmentConfigLoader(raw).load()
    assert config.genome is not None and config.genome.generated
    assert config.genome_config().sequences[0].base_id == "chr1"


def test_fasta_path_is_resolved_relative_to_config(tmp_path):
    path = tmp_path / "align.json"
    path.write_text(
        """{
          "groups": [
            {
              "id": "G",
              "count": 1,
              "region_len": {"min": 10, "max": 10},
              "identity": 1.0,
              "variable_positions": 0
            }
          ],
          "genome": {"source": "fasta", "path": "genome.fa"}
        }""",
        encoding="utf-8",
    )
    config = AlignmentConfigLoader(path).load()
    assert config.genome is not None
    assert config.genome.path == tmp_path / "genome.fa"


def test_locus_sets_region_length():
    raw = minimal_config()
    raw["groups"][0]["locus"] = {"contig": "chr1", "start": 10, "end": 20}
    raw["groups"][0].pop("region_len")
    config = AlignmentConfigLoader(raw).load()
    group = config.groups[0]
    assert group.region_len.minimum == 11
    assert group.locus is not None


def test_duplicate_groups_are_rejected():
    raw = minimal_config()
    raw["groups"].append(dict(raw["groups"][0]))
    with pytest.raises(ConfigError, match="Duplicate group"):
        AlignmentConfigLoader(raw).load()


def test_single_sequence_cannot_have_variable_positions():
    raw = minimal_config()
    raw["groups"][0]["count"] = 1
    with pytest.raises(ConfigError, match="count is 1"):
        AlignmentConfigLoader(raw).load()


def test_incompatible_identity_and_variation_are_rejected():
    raw = minimal_config()
    raw["groups"][0].update({"count": 10, "identity": 0.99, "variable_positions": 0.5})
    with pytest.raises(ConfigError, match="incompatible"):
        AlignmentConfigLoader(raw).load()


def test_invalid_gap_length_is_rejected():
    raw = minimal_config()
    raw["groups"][0]["gap_length"] = {"min": 5, "max": 2, "mean": 3}
    with pytest.raises(ConfigError, match="min"):
        AlignmentConfigLoader(raw).load()


def test_invalid_group_id_is_rejected():
    raw = minimal_config()
    raw["groups"][0]["id"] = "bad id"
    with pytest.raises(ConfigError, match="may only contain"):
        AlignmentConfigLoader(raw).load()


def test_invalid_locus_is_rejected():
    raw = minimal_config()
    raw["groups"][0]["locus"] = {"contig": "chr1", "start": 10, "end": 5}
    with pytest.raises(ConfigError, match="end"):
        AlignmentConfigLoader(raw).load()
