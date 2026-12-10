from pathlib import Path

from fastamodeller.alignment import AlignmentConfigLoader, generate_alignments


def write_genome(path: Path) -> None:
    path.write_text(
        ">chr1\n" + "ACGT" * 25 + "\n" + ">chr2\n" + "TTTT" * 12 + "\n",
        encoding="utf-8",
    )


def make_config():
    return {
        "molecule": "dna",
        "seed": 4,
        "groups": [
            {
                "id": "G1",
                "count": 2,
                "locus": {"contig": "chr1", "start": 10, "end": 30},
                "identity": 0.9,
                "gap_rate": 0,
                "variable_positions": 0,
            }
        ],
    }


def test_gff3_and_gtf_output(tmp_path):
    genome = tmp_path / "genome.fa"
    write_genome(genome)
    config = AlignmentConfigLoader(make_config()).load()
    queries = tmp_path / "queries.fa"
    gff = tmp_path / "annotations.gff3"
    gtf = tmp_path / "annotations.gtf"
    result = generate_alignments(
        config,
        genome_input=genome,
        sequences_output=queries,
        gff_output=gff,
        gtf_output=gtf,
    )
    assert result.gff_path == gff
    assert result.gtf_path == gtf

    gff_lines = gff.read_text(encoding="utf-8").splitlines()
    assert gff_lines[0] == "##gff-version 3"
    assert gff_lines[1] == "##sequence-region chr1 1 100"
    assert gff_lines[2] == "##sequence-region chr2 1 48"
    assert "\tgene\t10\t30\t" in gff_lines[3]
    assert "ID=gene:G1" in gff_lines[3]
    assert "n_queries=2" in gff_lines[3]
    assert "\tmRNA\t10\t30\t" in gff_lines[4]
    assert "ID=transcript:G1" in gff_lines[4]
    assert "\texon\t10\t30\t" in gff_lines[5]

    gtf_lines = gtf.read_text(encoding="utf-8").splitlines()
    assert "\tgene\t10\t30\t" in gtf_lines[0]
    assert 'gene_id "G1";' in gtf_lines[0]
    assert 'n_queries "2";' in gtf_lines[0]
    assert "\ttranscript\t10\t30\t" in gtf_lines[1]
    assert 'transcript_id "G1.t1";' in gtf_lines[1]
    assert "\texon\t10\t30\t" in gtf_lines[2]
    assert 'exon_number "1";' in gtf_lines[2]


def test_annotation_can_be_written_without_gff(tmp_path):
    genome = tmp_path / "genome.fa"
    write_genome(genome)
    config = AlignmentConfigLoader(make_config()).load()
    gtf = tmp_path / "only.gtf"
    generate_alignments(
        config,
        genome_input=genome,
        sequences_output=tmp_path / "queries.fa",
        gtf_output=gtf,
    )
    assert gtf.exists()
    assert "\tgene\t" in gtf.read_text(encoding="utf-8")


def test_same_annotation_path_is_rejected(tmp_path):
    genome = tmp_path / "genome.fa"
    write_genome(genome)
    config = AlignmentConfigLoader(make_config()).load()
    path = tmp_path / "both.gff3"
    try:
        generate_alignments(
            config,
            genome_input=genome,
            sequences_output=tmp_path / "queries.fa",
            gff_output=path,
            gtf_output=path,
        )
    except Exception as exc:
        assert "different" in str(exc)
    else:
        raise AssertionError("Expected an error for identical GFF/GTF paths")
