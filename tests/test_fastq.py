import gzip
import random
import re

import pytest

from fastamodeller.config.alphabets import DNA
from fastamodeller.config.composition import Composition
from fastamodeller.errors import ConfigError, GenerationError, OutputError
from fastamodeller.fastq.models import FastqRecord, FastqSettings, InsertSize, QualitySettings
from fastamodeller.fastq.quality import quality_model
from fastamodeller.fastq.sequence import reverse_complement
from fastamodeller.fastq.service import FastqReadGenerator
from fastamodeller.fastq.validation import parse_fastq_settings
from fastamodeller.fastq.writer import FastqOutput, format_fastq_record

COMPOSITION = Composition({"A": 1, "C": 1, "G": 1, "T": 1})


def test_quality_models():
    rng = random.Random(1)
    assert quality_model(QualitySettings(mode="constant", value=30)).scores(rng, 3) == [30, 30, 30]
    assert quality_model(
        QualitySettings(mode="profile", scores=(40, 39, 38))
    ).scores(rng, 5) == [40, 39, 38, 38, 38]
    uniform = quality_model(
        QualitySettings(mode="uniform", minimum=10, maximum=20)
    ).scores(rng, 20)
    assert all(10 <= score <= 20 for score in uniform)
    normal = quality_model(
        QualitySettings(mode="normal", minimum=10, maximum=20, mean=15, sd=3)
    ).scores(rng, 20)
    assert all(10 <= score <= 20 for score in normal)


def test_single_end_without_read_length():
    settings = FastqSettings()
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTACGT", "id", "desc", COMPOSITION, random.Random(2))
    )
    assert len(reads) == 1
    assert reads[0].identifier == "id"
    assert len(reads[0].quality_scores) == 8


def test_single_end_splits_into_reads():
    settings = FastqSettings(read_length=3)
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTACGT", "id", "desc", COMPOSITION, random.Random(3))
    )
    assert [read.sequence for read in reads] == ["ACG", "TAC", "GT"]
    assert [read.identifier for read in reads] == ["id_read1", "id_read2", "id_read3"]
    assert all("[offset=" in read.description for read in reads)


def test_paired_end_produces_r1_and_r2():
    settings = FastqSettings(
        read_length=4,
        paired_end=True,
        insert_size=InsertSize(8, 10, 9),
        pairs_per_sequence=2,
    )
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTACGTACGTACGT", "id", "desc", COMPOSITION, random.Random(4))
    )
    assert len(reads) == 4
    assert [read.read_number for read in reads] == [1, 2, 1, 2]
    assert reads[0].identifier.endswith("/1")
    assert reads[1].identifier.endswith("/2")
    match = re.search(r"\[fragment_start=(\d+)\] \[fragment_end=(\d+)\]", reads[0].description)
    assert match is not None
    start, end = int(match.group(1)), int(match.group(2))
    source = "ACGTACGTACGTACGT"
    fragment = source[start:end]
    assert reads[0].sequence == fragment[:4]
    assert reads[1].sequence == reverse_complement(fragment[-4:], DNA)


def test_quality_errors_change_only_generated_read():
    settings = FastqSettings(
        quality=QualitySettings(mode="constant", value=0),
        simulate_errors=True,
    )
    generator = FastqReadGenerator(settings, DNA)
    source = "ACGTACGT"
    reads = list(
        generator.reads(source, "id", "desc", COMPOSITION, random.Random(5))
    )
    assert reads[0].sequence != source
    assert "[simulated_errors=true]" in reads[0].description
    assert len(reads[0].quality_scores) == len(source)


def test_paired_missing_insert_size_is_rejected():
    with pytest.raises(GenerationError):
        list(
            FastqReadGenerator(
                FastqSettings(read_length=4, paired_end=True),
                DNA,
            ).reads("ACGTACGT", "id", "", COMPOSITION, random.Random(6))
        )


def test_parse_fastq_settings():
    settings = parse_fastq_settings(
        {
            "quality": {"mode": "uniform", "min": 10, "max": 20},
            "read_length": 5,
            "paired_end": True,
            "pairs_per_sequence": 2,
            "simulate_errors": True,
        }
    )
    assert settings is not None
    assert settings.read_length == 5
    assert settings.paired_end
    assert settings.insert_size is not None
    assert settings.pairs_per_sequence == 2
    assert settings.simulate_errors


def test_parse_fastq_settings_rejects_invalid_quality():
    with pytest.raises(ConfigError):
        parse_fastq_settings({"quality": {"mode": "constant", "value": 200}})


def test_fastq_formatting_and_gzip(tmp_path):
    record = FastqRecord("id", "ACGT", (30, 30, 30, 30), "desc")
    text = format_fastq_record(record)
    assert text == "@id desc\nACGT\n+\n????\n"
    path = tmp_path / "reads.fastq.gz"
    with FastqOutput(path, FastqSettings()) as output:
        output.write(record)
    with gzip.open(path, "rt", encoding="utf-8") as file:
        assert file.read() == text


def test_fastq_record_length_mismatch():
    record = FastqRecord("id", "ACGT", (30, 30), "desc")
    with pytest.raises(OutputError):
        format_fastq_record(record)

def test_single_end_read_through_adapter():
    settings = FastqSettings(read_length=10, adapter_3prime="AGATCGGAAG")
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTACGT", "id", "desc", COMPOSITION, random.Random(7))
    )
    assert len(reads) == 1
    assert reads[0].sequence == "ACGTACGTAG"
    assert len(reads[0].quality_scores) == 10
    assert "[adapter_readthrough=true]" in reads[0].description
    assert "[cycles=10]" in reads[0].description


def test_adapter_must_cover_remaining_cycles():
    settings = FastqSettings(read_length=12, adapter_3prime="AG")
    generator = FastqReadGenerator(settings, DNA)
    with pytest.raises(GenerationError, match="too short"):
        list(generator.reads("ACGTACGT", "id", "", COMPOSITION, random.Random(8)))


def test_paired_read_through_uses_reverse_complement_adapter():
    settings = FastqSettings(
        read_length=10,
        paired_end=True,
        insert_size=InsertSize(6, 6, 6),
        adapter_3prime="AGATCGGAAG",
    )
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTAC", "id", "desc", COMPOSITION, random.Random(9))
    )
    assert len(reads) == 2
    assert reads[0].sequence == "ACGTACAGAT"
    assert reads[1].sequence == "GTACGTCTTC"
    assert len(reads[0].quality_scores) == 10
    assert len(reads[1].quality_scores) == 10


def test_adapter_is_not_mutated_by_simulated_errors():
    settings = FastqSettings(
        read_length=10,
        adapter_3prime="AGAT",
        quality=QualitySettings(mode="constant", value=0),
        simulate_errors=True,
    )
    generator = FastqReadGenerator(settings, DNA)
    reads = list(
        generator.reads("ACGTACGT", "id", "", COMPOSITION, random.Random(10))
    )
    assert reads[0].sequence[-2:] == "AG"
    assert reads[0].sequence[:8] != "ACGTACGT"


def test_cycles_alias_and_conflict():
    settings = parse_fastq_settings({"cycles": 5}, sequence_type=DNA)
    assert settings is not None
    assert settings.cycles == 5
    with pytest.raises(ConfigError, match="must match"):
        parse_fastq_settings(
            {"cycles": 5, "read_length": 6},
            sequence_type=DNA,
        )


def test_adapter_requires_cycles():
    with pytest.raises(ConfigError, match="cycles"):
        parse_fastq_settings(
            {"adapter_3prime": "AGAT"},
            sequence_type=DNA,
        )
