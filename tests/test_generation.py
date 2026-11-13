import pytest
from conftest import base_config

from fastamodeller.errors import GenerationError
from fastamodeller.generation.service import GenerationService


def _config(load_config, **overrides):
    return load_config(base_config(**overrides))


def generate_sequences(config, seed=0):
    records = []
    result = GenerationService(config, seed=seed).generate(on_record=records.append)
    return result, records


def test_final_length_is_within_bounds(load_config):
    config = _config(
        load_config,
        seed=0,
        sequences=[
            {
                "base_id": "L",
                "generate": 50,
                "min_len": 20,
                "max_len": 40,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
                "repeats": [
                    {"likelihood": 1, "pattern": "AA", "pattern_min_reps": 1, "pattern_max_reps": 5}
                ],
                "inserts": [
                    {
                        "total": 20,
                        "min_split": 0,
                        "max_split": 2,
                        "ave_gap": 2,
                        "sd_gap": 1,
                        "mutation_rate": 0.1,
                        "sequence": "CCCCGGGG",
                    }
                ],
            }
        ],
    )
    _, records = generate_sequences(config)
    assert len(records) == 50
    assert all(20 <= len(record.sequence) <= 40 for record in records)


def test_insert_total_is_guaranteed(load_config):
    config = _config(
        load_config,
        sequences=[
            {
                "base_id": "I",
                "generate": 3,
                "min_len": 50,
                "max_len": 60,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
                "inserts": [
                    {
                        "total": 10,
                        "min_split": 0,
                        "max_split": 0,
                        "ave_gap": 0,
                        "sd_gap": 0,
                        "mutation_rate": 0,
                        "sequence": "CCCC",
                    }
                ],
            }
        ],
    )
    result, records = generate_sequences(config)
    assert result.reports[0].total_inserts == 10
    occurrences = [insert for record in records for insert in record.inserts]
    assert len(occurrences) == 10
    assert all(occurrence.sequence == "CCCC" for occurrence in occurrences)


def test_repeats_are_per_sequence(load_config):
    config = _config(
        load_config,
        sequences=[
            {
                "base_id": "R",
                "generate": 4,
                "min_len": 50,
                "max_len": 50,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
                "repeats": [
                    {"likelihood": 1, "pattern": "AT", "pattern_min_reps": 1, "pattern_max_reps": 1}
                ],
            }
        ],
    )
    result, records = generate_sequences(config)
    assert result.reports[0].total_repeats == 4
    assert all(len(record.repeats) == 1 for record in records)


def test_same_seed_is_reproducible(load_config):
    config = _config(load_config)
    _, first = generate_sequences(config, seed=123)
    _, second = generate_sequences(config, seed=123)
    assert [record.sequence for record in first] == [record.sequence for record in second]


def test_zero_seed_is_used(load_config):
    config = _config(load_config, seed=0)
    result = GenerationService(config).generate()
    assert result.seed == 0


def test_different_seeds_change_sequences(load_config):
    config = _config(load_config, sequences=[base_config()["sequences"][0] | {"generate": 1, "min_len": 100, "max_len": 100}])
    _, first = generate_sequences(config, seed=1)
    _, second = generate_sequences(config, seed=2)
    assert first[0].sequence != second[0].sequence


def test_generate_zero_produces_empty_report(load_config):
    config = _config(
        load_config,
        sequences=[{"base_id": "Z", "generate": 0, "min_len": 0, "max_len": 0}],
    )
    result, records = generate_sequences(config)
    assert records == []
    assert result.reports[0].sequence_num == 0
    assert result.reports[0].ave_len == 0


def test_added_length_over_max_raises(load_config):
    config = _config(
        load_config,
        sequences=[
            {
                "base_id": "E",
                "generate": 1,
                "min_len": 0,
                "max_len": 5,
                "proportion": {"A": 1},
                "inserts": [
                    {
                        "total": 1,
                        "min_split": 0,
                        "max_split": 0,
                        "ave_gap": 0,
                        "sd_gap": 0,
                        "mutation_rate": 0,
                        "sequence": "ACGTACGT",
                    }
                ],
            }
        ],
    )
    with pytest.raises(GenerationError, match="exceeds max_len"):
        generate_sequences(config)


def test_protein_generation_uses_alphabet(load_config):
    config = _config(
        load_config,
        molecule="protein",
        sequences=[
            {
                "base_id": "P",
                "generate": 10,
                "min_len": 20,
                "max_len": 30,
                "proportion": {"A": 1, "C": 1, "D": 1, "X": 1},
                "repeats": [{"likelihood": 0.5, "pattern": "AC", "pattern_min_reps": 1, "pattern_max_reps": 2}],
                "inserts": [
                    {
                        "total": 3,
                        "min_split": 1,
                        "max_split": 2,
                        "ave_gap": 1,
                        "sd_gap": 0,
                        "mutation_rate": 0.2,
                        "sequence": "ACDX",
                    }
                ],
            }
        ],
    )
    _, records = generate_sequences(config)
    allowed = set("ACDEFGHIKLMNPQRSTVWYBZXJUO")
    assert all(set(record.sequence) <= allowed for record in records)


def test_gaps_are_non_negative(load_config):
    config = _config(
        load_config,
        sequences=[
            {
                "base_id": "G",
                "generate": 20,
                "min_len": 100,
                "max_len": 100,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
                "inserts": [
                    {
                        "total": 20,
                        "min_split": 1,
                        "max_split": 1,
                        "ave_gap": 0,
                        "sd_gap": 10,
                        "mutation_rate": 0,
                        "sequence": "ACGTACGT",
                    }
                ],
            }
        ],
    )
    _, records = generate_sequences(config)
    assert all(insert.gaps == 1 for record in records for insert in record.inserts)
