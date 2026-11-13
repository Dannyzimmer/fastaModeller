from conftest import base_config

from fastamodeller.generation.service import GenerationService
from fastamodeller.reporting.formatter import format_report


def generate(config, seed=0):
    records = []
    result = GenerationService(config, seed=seed).generate(on_record=records.append)
    return result, records


def test_single_sequence_average_length_is_sequence_length(load_config):
    config = load_config(
        base_config(
            sequences=[
                {
                    "base_id": "ONE",
                    "generate": 1,
                    "min_len": 37,
                    "max_len": 37,
                    "proportion": {"A": 1},
                }
            ]
        )
    )
    result, records = generate(config)
    assert result.reports[0].ave_len == 37
    assert result.reports[0].ave_len != 1


def test_report_does_not_require_all_nucleotides(load_config):
    config = load_config(
        base_config(
            sequences=[
                {"base_id": "A", "generate": 2, "min_len": 5, "max_len": 5, "proportion": {"A": 1}}
            ]
        )
    )
    result, _ = generate(config)
    lines = format_report(result)
    assert any("COMPOSITION" in line for line in lines)
    assert result.reports[0].composition == {"A": 1.0}


def test_empty_sequences_do_not_divide_by_zero(load_config):
    config = load_config(
        base_config(
            sequences=[{"base_id": "EMPTY", "generate": 2, "min_len": 0, "max_len": 0}]
        )
    )
    result, records = generate(config)
    assert all(record.sequence == "" for record in records)
    assert result.reports[0].composition == {}
    assert result.reports[0].gc == 0.0
    assert format_report(result)


def test_duplicate_inserts_are_counted_independently(load_config):
    config = load_config(
        base_config(
            sequences=[
                {
                    "base_id": "DUP",
                    "generate": 1,
                    "min_len": 20,
                    "max_len": 20,
                    "proportion": {"A": 1},
                    "inserts": [
                        {
                            "total": 2,
                            "min_split": 0,
                            "max_split": 0,
                            "ave_gap": 0,
                            "sd_gap": 0,
                            "mutation_rate": 0,
                            "sequence": "CCCC",
                        }
                    ],
                }
            ]
        )
    )
    result, _ = generate(config)
    report = result.reports[0]
    assert report.total_inserts == 2
    assert list(report.inserts.values()) == [2]


def test_gc_and_ambiguous_fraction(load_config):
    config = load_config(
        {
            "molecule": "dna",
            "seed": 1,
            "sequences": [
                {
                    "base_id": "GC",
                    "generate": 1,
                    "min_len": 100,
                    "max_len": 100,
                    "proportion": {"A": 1, "C": 1, "G": 1, "T": 1, "N": 0.5},
                }
            ],
        }
    )
    result, _ = generate(config)
    report = result.reports[0]
    assert 0 <= report.gc <= 1
    assert report.ambiguous_fraction > 0


def test_gc_is_none_for_protein(load_config):
    config = load_config(
        {
            "molecule": "protein",
            "seed": 1,
            "sequences": [
                {
                    "base_id": "P",
                    "generate": 1,
                    "min_len": 10,
                    "max_len": 10,
                    "proportion": {"A": 1, "C": 1},
                }
            ],
        }
    )
    result, _ = generate(config)
    assert result.reports[0].gc is None


def test_formatter_contains_seed_and_batches(load_config):
    result, _ = generate(load_config(base_config()))
    lines = format_report(result)
    assert lines[0] == "SEED"
    assert str(result.seed) in lines[1]
    assert "BATCH" in lines
    assert "COMPOSITION" in lines
    assert "INSERTS" in lines
    assert "REPEATS" in lines
