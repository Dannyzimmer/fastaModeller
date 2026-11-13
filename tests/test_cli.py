import json

from click.testing import CliRunner
from conftest import base_config

from fastamodeller.cli import cli


def test_generate_stdout_is_clean_fasta(write_config):
    runner = CliRunner()
    path = write_config(base_config())
    result = runner.invoke(cli, ["generate", str(path), "--seed", "0"])
    assert result.exit_code == 0, result.output
    assert result.stdout.startswith(">")
    assert "Seed: 0" in result.stderr
    assert "Seed: 0" not in result.stdout


def test_only_report_has_no_fasta(write_config):
    runner = CliRunner()
    path = write_config(base_config())
    result = runner.invoke(cli, ["generate", str(path), "--only-report"])
    assert result.exit_code == 0
    assert "SEED" in result.stdout
    assert not result.stdout.lstrip().startswith(">")


def test_report_and_only_report_are_incompatible(write_config):
    runner = CliRunner()
    path = write_config(base_config())
    result = runner.invoke(
        cli,
        ["generate", str(path), "--report", "report.txt", "--only-report"],
    )
    assert result.exit_code == 2
    assert "cannot be used together" in result.stderr


def test_output_and_report_files(write_config, tmp_path):
    runner = CliRunner()
    path = write_config(base_config())
    fasta = tmp_path / "out.fasta"
    report = tmp_path / "report.txt"
    result = runner.invoke(
        cli,
        ["generate", str(path), "-o", str(fasta), "-r", str(report)],
    )
    assert result.exit_code == 0, result.output
    assert fasta.read_text(encoding="utf-8").startswith(">")
    assert "SEED" in report.read_text(encoding="utf-8")


def test_validate_valid_and_invalid(write_config, tmp_path):
    runner = CliRunner()
    path = write_config(base_config())
    result = runner.invoke(cli, ["validate", str(path)])
    assert result.exit_code == 0
    assert "valid" in result.stdout

    invalid = tmp_path / "invalid.json"
    invalid.write_text("{not json}", encoding="utf-8")
    result = runner.invoke(cli, ["validate", str(invalid)])
    assert result.exit_code == 1
    assert "Invalid JSON" in result.stderr


def test_template_command(tmp_path):
    runner = CliRunner()
    result = runner.invoke(cli, ["template", str(tmp_path)])
    assert result.exit_code == 0
    assert (tmp_path / "fasta_config.json").exists()


def test_generate_from_stdin():
    runner = CliRunner()
    result = runner.invoke(
        cli,
        ["generate", "-", "-q"],
        input=json.dumps(base_config()),
    )
    assert result.exit_code == 0, result.output
    assert result.stdout.startswith(">")
    assert "Seed:" not in result.stdout


def test_validate_from_stdin():
    runner = CliRunner()
    result = runner.invoke(cli, ["validate", "-"], input=json.dumps(base_config()))
    assert result.exit_code == 0
    assert "Configuration is valid" in result.stdout


def test_seed_zero_reproducible(write_config, tmp_path):
    runner = CliRunner()
    path = write_config(base_config())
    first = tmp_path / "a.fasta"
    second = tmp_path / "b.fasta"
    assert runner.invoke(cli, ["generate", str(path), "-o", str(first), "-s", "0", "-q"]).exit_code == 0
    assert runner.invoke(cli, ["generate", str(path), "-o", str(second), "-s", "0", "-q"]).exit_code == 0
    assert first.read_text(encoding="utf-8") == second.read_text(encoding="utf-8")
