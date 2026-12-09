import json

from click.testing import CliRunner

from fastamodeller.cli import cli


def fastq_config(**overrides):
    config = {
        "molecule": "dna",
        "seed": 5,
        "id_padding": 3,
        "fastq": {
            "quality": {"mode": "constant", "value": 30},
            "read_length": 10,
            "paired_end": False,
            "simulate_errors": False,
        },
        "sequences": [
            {
                "base_id": "R",
                "generate": 1,
                "min_len": 30,
                "max_len": 30,
            }
        ],
    }
    config.update(overrides)
    return config


def test_generate_fastq(tmp_path):
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(fastq_config()), encoding="utf-8")
    fasta = tmp_path / "out.fa"
    fastq = tmp_path / "out.fastq"
    result = CliRunner().invoke(
        cli,
        ["generate", str(config_path), "-o", str(fasta), "--fastq-out", str(fastq), "-q"],
    )
    assert result.exit_code == 0, result.output
    text = fastq.read_text(encoding="utf-8")
    assert text.startswith("@R001_read1")
    assert "????" in text


def test_generate_paired_fastq_warns(tmp_path):
    config = fastq_config()
    config["fastq"].update(
        {
            "paired_end": True,
            "read_length": 10,
            "insert_size": {"min": 20, "max": 30, "mean": 24},
            "simulate_errors": True,
        }
    )
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    result = CliRunner().invoke(
        cli,
        [
            "generate",
            str(config_path),
            "-o",
            str(tmp_path / "out.fa"),
            "--fastq-out",
            str(tmp_path / "r1.fastq"),
            "--fastq-r2-out",
            str(tmp_path / "r2.fastq"),
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    assert "simulated sequencing errors" in result.stderr
    assert "[simulated_errors=true]" in (tmp_path / "r1.fastq").read_text(encoding="utf-8")


def test_standalone_fastq_command(tmp_path):
    input_path = tmp_path / "input.fa"
    input_path.write_text(">seq1 desc\nACGTACGTACGT\n", encoding="utf-8")
    settings_path = tmp_path / "fastq.json"
    settings_path.write_text(
        json.dumps(
            {
                "fastq": {
                    "quality": {"mode": "constant", "value": 30},
                    "read_length": 4,
                    "paired_end": False,
                }
            }
        ),
        encoding="utf-8",
    )
    output = tmp_path / "reads.fastq"
    result = CliRunner().invoke(
        cli,
        [
            "fastq",
            str(input_path),
            "-o",
            str(output),
            "--fastq-config",
            str(settings_path),
        ],
    )
    assert result.exit_code == 0, result.output
    assert output.read_text(encoding="utf-8").startswith("@seq1_read1 desc")


def test_fastq_rejects_protein_config(tmp_path):
    config = fastq_config(molecule="protein")
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    result = CliRunner().invoke(
        cli,
        [
            "generate",
            str(config_path),
            "-o",
            str(tmp_path / "out.fa"),
            "--fastq-out",
            str(tmp_path / "out.fastq"),
            "-q",
        ],
    )
    assert result.exit_code == 1
    assert "DNA or RNA" in result.stderr

def test_alignments_fastq(tmp_path):
    config = {
        "molecule": "dna",
        "seed": 8,
        "genome": {
            "source": "generate",
            "sequences": [
                {"base_id": "chr", "generate": 1, "min_len": 500, "max_len": 500}
            ],
        },
        "fastq": {
            "quality": {"mode": "constant", "value": 30},
            "read_length": 10,
            "paired_end": False,
        },
        "groups": [
            {
                "id": "G",
                "count": 1,
                "region_len": {"min": 50, "max": 50},
                "identity": 0.9,
                "gap_rate": 0,
                "variable_positions": 0,
            }
        ],
    }
    config_path = tmp_path / "alignment.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    fastq = tmp_path / "queries.fastq"
    result = CliRunner().invoke(
        cli,
        [
            "alignments",
            str(config_path),
            "--genome-out",
            str(tmp_path / "genome.fa"),
            "--sequences-out",
            str(tmp_path / "queries.fa"),
            "--fastq-out",
            str(fastq),
            "-q",
        ],
    )
    assert result.exit_code == 0, result.output
    assert fastq.read_text(encoding="utf-8").startswith("@G_0001_read1")
