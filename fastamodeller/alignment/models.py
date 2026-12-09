"""Immutable models for synthetic alignment generation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..config.alphabets import SequenceType
from ..config.composition import Composition
from ..config.models import Config, SequenceSpec
from ..fastq.models import FastqSettings


@dataclass(frozen=True)
class Locus:
    """A 1-based inclusive reference interval."""

    contig: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class RegionLength:
    minimum: int
    maximum: int


@dataclass(frozen=True)
class GapLength:
    minimum: int
    maximum: int
    mean: float


@dataclass(frozen=True)
class GenomeSpec:
    source: str
    path: Path | None = None
    sequences: tuple[SequenceSpec, ...] = ()

    @property
    def generated(self) -> bool:
        return self.source == "generate"


@dataclass(frozen=True)
class GroupSpec:
    group_id: str
    count: int
    region_len: RegionLength
    identity: float
    gap_rate: float
    indel_deletion_fraction: float
    gap_length: GapLength
    variable_positions: float
    proportion: Composition
    locus: Locus | None = None


@dataclass(frozen=True)
class AlignmentConfig:
    sequence_type: SequenceType
    seed: int | None
    id_padding: int
    seq_wrap: int | None
    genome: GenomeSpec | None
    groups: tuple[GroupSpec, ...]
    fastq: FastqSettings | None = None

    @property
    def molecule(self) -> str:
        return self.sequence_type.name

    @property
    def total_sequences(self) -> int:
        return sum(group.count for group in self.groups)

    def genome_config(self) -> Config:
        """Build the nested generation config used to create a genome."""
        if self.genome is None or not self.genome.generated:
            raise ValueError("This alignment config does not generate a genome")
        return Config(
            sequence_type=self.sequence_type,
            id_padding=self.id_padding,
            seq_wrap=self.seq_wrap,
            seed=self.seed,
            sequences=self.genome.sequences,
        )
