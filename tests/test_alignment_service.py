from pathlib import Path

import pytest

from fastamodeller.alignment import AlignmentConfigLoader, generate_alignments
from fastamodeller.errors import ConfigError


def generated_config(**group_overrides):
    group = {
        "id": "G1",
        "count": 3,
        "region_len": {"min": 100, "max": 150},
        "identity": 0.9,
        "gap_rate": 0.02,
        "gap_length": {"min": 1, "max": 4, "mean": 2},
        "variable_positions": 0.05,
    }
    group.update(group_overrides)
    return {
        "molecule": "dna",
        "seed": 11,
        "id_padding": 3,
        "genome": {
            "source": "generate",
            "sequences": [
                {
                    "base_id": "chr",
                    "generate": 1,
                    "min_len": 1000,
                    "max_len": 1000,
                }
            ],
        },
        "groups": [group],
    }


def read_fasta(path: Path) -> dict[str, str]:
    entries = {}
    name = None
    chunks = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                entries[name] = "".join(chunks)
            name = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        entries[name] = "".join(chunks)
    return entries


def test_generated_genome_and_queries(tmp_path):
    config = AlignmentConfigLoader(generated_config()).load()
    genome_path = tmp_path / "genome.fa"
    queries_path = tmp_path / "queries.fa"
    result = generate_alignments(
        config,
        genome_output=genome_path,
        sequences_output=queries_path,
    )
    assert result.seed == 11
    assert genome_path.exists()
    assert queries_path.exists()
    genome = read_fasta(genome_path)
    queries = read_fasta(queries_path)
    assert len(genome) == 1
    assert len(queries) == 3
    assert all("[group=G1]" in name for name in queries)
    assert all("[locus=chr" in name for name in queries)
    assert all("[length=" in name for name in queries)
    assert all("-" not in sequence for sequence in queries.values())


def test_input_genome_only_writes_queries(tmp_path):
    genome_path = tmp_path / "genome.fa"
    genome_path.write_text(
        ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        encoding="utf-8",
    )
    config = AlignmentConfigLoader(
        {
            "molecule": "dna",
            "seed": 2,
            "groups": [
                {
                    "id": "P",
                    "count": 2,
                    "region_len": {"min": 10, "max": 10},
                    "identity": 0.8,
                    "gap_rate": 0,
                    "variable_positions": 0.1,
                }
            ],
        }
    ).load()
    queries_path = tmp_path / "queries.fa"
    generate_alignments(
        config,
        genome_input=genome_path,
        sequences_output=queries_path,
    )
    assert not (tmp_path / "generated_genome.fa").exists()
    queries = read_fasta(queries_path)
    assert len(queries) == 2
    assert all("[locus=chr1:" in name for name in queries)


def test_protein_alignment(tmp_path):
    raw = generated_config()
    raw["molecule"] = "protein"
    raw["genome"]["sequences"][0]["proportion"] = {"A": 1, "C": 1, "D": 1, "E": 1}
    raw["groups"][0].update({"count": 2, "region_len": {"min": 50, "max": 50}})
    config = AlignmentConfigLoader(raw).load()
    genome_path = tmp_path / "proteome.fa"
    queries_path = tmp_path / "queries.fa"
    generate_alignments(
        config,
        genome_output=genome_path,
        sequences_output=queries_path,
    )
    queries = read_fasta(queries_path)
    assert len(queries) == 2
    assert all(set(sequence) <= set("ACDEFGHIKLMNPQRSTVWYBZXJUO*") for sequence in queries.values())


def test_missing_genome_is_rejected(tmp_path):
    config = AlignmentConfigLoader(
        {
            "groups": [
                {
                    "id": "G",
                    "count": 1,
                    "region_len": {"min": 10, "max": 10},
                    "identity": 1.0,
                    "variable_positions": 0,
                }
            ]
        }
    ).load()
    with pytest.raises(ConfigError, match="No genome"):
        generate_alignments(config, sequences_output=tmp_path / "q.fa")


def test_output_cannot_overwrite_input(tmp_path):
    genome_path = tmp_path / "genome.fa"
    genome_path.write_text(">chr\nACGTACGTACGT\n", encoding="utf-8")
    config = AlignmentConfigLoader(
        {
            "groups": [
                {
                    "id": "G",
                    "count": 1,
                    "region_len": {"min": 4, "max": 4},
                    "identity": 1.0,
                    "variable_positions": 0,
                }
            ]
        }
    ).load()
    with pytest.raises(ConfigError, match="overwrite"):
        generate_alignments(
            config,
            genome_input=genome_path,
            sequences_output=genome_path,
        )
