from pathlib import Path

from conftest import base_config

from fastamodeller.config.loader import ConfigLoader
from fastamodeller.generation.models import SequenceRecord
from fastamodeller.generation.service import generate_to_files
from fastamodeller.output.writers import format_fasta_record, wrap_sequence


def test_wrap_sequence():
    assert wrap_sequence("ACGTACGT", 4) == "ACGT\nACGT"
    assert wrap_sequence("ACGT", None) == "ACGT"
    assert wrap_sequence("", 4) == ""


def test_format_fasta_record():
    record = SequenceRecord(base_id="ID", index=3, sequence="ACGT")
    assert format_fasta_record(record, padding=4, wrap=2) == ">ID0003 [length=4]\nAC\nGT\n"


def test_generate_to_files_config_only_skips_generation(tmp_path):
    config = ConfigLoader(base_config()).load()
    path = tmp_path / "config.json"
    result = generate_to_files(config, config_path=path)
    assert result is None
    assert "molecule" in path.read_text(encoding="utf-8")


def test_generate_to_files_writes_both_outputs(tmp_path):
    config = ConfigLoader(base_config()).load()
    fasta = tmp_path / "out.fasta"
    report = tmp_path / "report.txt"
    result = generate_to_files(config, fasta_path=fasta, report_path=report)
    assert result is not None
    assert fasta.read_text(encoding="utf-8").startswith(">")
    assert "SEED" in report.read_text(encoding="utf-8")


def test_atomic_output_does_not_leave_partial_file(tmp_path):
    config = ConfigLoader(base_config()).load()
    target = tmp_path / "out.fasta"
    target.write_text("old", encoding="utf-8")
    generate_to_files(config, fasta_path=target)
    assert target.read_text(encoding="utf-8").startswith(">")
    assert not list(Path(tmp_path).glob("*.tmp"))
