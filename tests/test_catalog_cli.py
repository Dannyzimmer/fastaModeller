import json

from click.testing import CliRunner

from fastamodeller.cli import cli


def write_genome(tmp_path):
    path = tmp_path / "genome.fa"
    path.write_text(
        ">chr1 description\nACGTACGTAC\nGTACGT\n>chr2\nTTTTCCCC\n",
        encoding="utf-8",
    )
    return path


def test_catalog_tsv(tmp_path):
    result = CliRunner().invoke(cli, ["catalog", str(write_genome(tmp_path))])
    assert result.exit_code == 0, result.output
    assert result.stdout.splitlines() == ["name\tlength", "chr1\t16", "chr2\t8"]


def test_catalog_json(tmp_path):
    result = CliRunner().invoke(
        cli,
        ["catalog", "--json", str(write_genome(tmp_path))],
    )
    assert result.exit_code == 0, result.output
    payload = json.loads(result.stdout)
    assert payload == {
        "count": 2,
        "total_length": 24,
        "contigs": [
            {"name": "chr1", "length": 16},
            {"name": "chr2", "length": 8},
        ],
    }


def test_catalog_lists_empty_contigs(tmp_path):
    path = tmp_path / "empty.fa"
    path.write_text(">chr1\nACGT\n>empty\n>chr2\nTTTT\n", encoding="utf-8")
    result = CliRunner().invoke(cli, ["catalog", "--json", str(path)])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.stdout)
    assert payload["contigs"][1] == {"name": "empty", "length": 0}


def test_catalog_rejects_duplicate_contigs(tmp_path):
    path = tmp_path / "bad.fa"
    path.write_text(">chr1\nACGT\n>chr1\nTTTT\n", encoding="utf-8")
    result = CliRunner().invoke(cli, ["catalog", str(path)])
    assert result.exit_code == 1
    assert "Duplicate" in result.stderr


def test_catalog_missing_file(tmp_path):
    result = CliRunner().invoke(cli, ["catalog", str(tmp_path / "missing.fa")])
    assert result.exit_code == 2
