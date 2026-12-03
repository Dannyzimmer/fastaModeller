import pytest

from fastamodeller.alignment.fasta_catalog import FastaCatalog
from fastamodeller.alignment.fasta_stream import RegionRequest, iter_regions
from fastamodeller.config.alphabets import DNA
from fastamodeller.errors import ConfigError


def write_fasta(path):
    path.write_text(
        ">chr1 description\nACGTACGTAC\nGTACGT\n>chr2\nTTTTCCCC\nAAAAGGGG\n",
        encoding="utf-8",
    )
    return path


def test_catalog_lengths(tmp_path):
    catalog = FastaCatalog.scan(write_fasta(tmp_path / "g.fa"))
    assert catalog.names() == ("chr1", "chr2")
    assert catalog.length("chr1") == 16
    assert catalog.length("chr2") == 16


def test_stream_extracts_across_lines(tmp_path):
    path = write_fasta(tmp_path / "g.fa")
    slices = list(
        iter_regions(
            path,
            [
                RegionRequest("a", "chr1", 2, 11),
                RegionRequest("b", "chr2", 5, 9),
            ],
            DNA,
        )
    )
    by_key = {item.key: item for item in slices}
    assert by_key["a"].sequence == "GTACGTACG"
    assert by_key["b"].sequence == "CCCA"
    assert by_key["a"].start == 2
    assert by_key["a"].end == 11


def test_stream_rejects_missing_region(tmp_path):
    path = write_fasta(tmp_path / "g.fa")
    with pytest.raises(ConfigError, match="ended before"):
        list(iter_regions(path, [RegionRequest("a", "chr1", 10, 30)], DNA))


def test_catalog_rejects_duplicate_contigs(tmp_path):
    path = tmp_path / "bad.fa"
    path.write_text(">chr1\nACGT\n>chr1\nACGT\n", encoding="utf-8")
    with pytest.raises(ConfigError, match="Duplicate"):
        FastaCatalog.scan(path)
