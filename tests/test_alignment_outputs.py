from pathlib import Path

from fastamodeller.alignment import AlignmentConfigLoader, generate_alignments


def alignment_config():
    return {
        "molecule": "dna",
        "seed": 21,
        "id_padding": 3,
        "genome": {
            "source": "generate",
            "sequences": [
                {"base_id": "chr", "generate": 1, "min_len": 1000, "max_len": 1000}
            ],
        },
        "groups": [
            {
                "id": "G1",
                "count": 3,
                "region_len": {"min": 200, "max": 200},
                "identity": 0.9,
                "gap_rate": 0.03,
                "gap_length": {"min": 1, "max": 5, "mean": 2},
                "variable_positions": 0.05,
            }
        ],
    }


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    header = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                records[header] = "".join(chunks)
            header = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        records[header] = "".join(chunks)
    return records


def test_aligned_output_and_report(tmp_path):
    config = AlignmentConfigLoader(alignment_config()).load()
    genome_path = tmp_path / "genome.fa"
    sequences_path = tmp_path / "queries.fa"
    aligned_dir = tmp_path / "aligned"
    report_path = tmp_path / "report.txt"
    result = generate_alignments(
        config,
        genome_output=genome_path,
        sequences_output=sequences_path,
        aligned_dir=aligned_dir,
        report_path=report_path,
    )

    assert result.aligned_dir == aligned_dir
    assert result.report_path == report_path
    files = sorted(aligned_dir.glob("*.aligned.fa"))
    assert len(files) == 1
    aligned = read_fasta(files[0])
    sequences = read_fasta(sequences_path)
    reference_headers = [header for header in aligned if "[reference=true]" in header]
    assert len(reference_headers) == 1
    assert all(len(sequence) == len(aligned[reference_headers[0]]) for sequence in aligned.values())

    for header, sequence in sequences.items():
        aligned_header = next(item for item in aligned if item.startswith(header.split()[0]))
        assert aligned[aligned_header].replace("-", "") == sequence

    report = report_path.read_text(encoding="utf-8")
    assert "GROUP" in report
    assert "SEQUENCES" in report
    assert "G1" in report
    assert "G1_001" in report


def test_aligned_output_can_omit_reference(tmp_path):
    config = AlignmentConfigLoader(alignment_config()).load()
    aligned_dir = tmp_path / "aligned"
    generate_alignments(
        config,
        genome_output=tmp_path / "genome.fa",
        sequences_output=tmp_path / "queries.fa",
        aligned_dir=aligned_dir,
        include_reference=False,
    )
    aligned = read_fasta(next(aligned_dir.glob("*.aligned.fa")))
    assert not any("[reference=true]" in header for header in aligned)
    assert len(aligned) == 3


def test_report_can_be_generated_without_aligned_output(tmp_path):
    config = AlignmentConfigLoader(alignment_config()).load()
    report_path = tmp_path / "report.txt"
    generate_alignments(
        config,
        genome_output=tmp_path / "genome.fa",
        sequences_output=tmp_path / "queries.fa",
        report_path=report_path,
    )
    assert report_path.exists()
    assert not (tmp_path / "aligned").exists()
