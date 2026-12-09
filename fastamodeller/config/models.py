"""Immutable configuration models."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from ..fastq.models import FastqSettings
from .alphabets import SequenceType
from .composition import Composition


@dataclass(frozen=True)
class Repeat:
    likelihood: float
    pattern: str
    pattern_min_reps: int
    pattern_max_reps: int


@dataclass(frozen=True)
class Insert:
    total: int
    min_split: int
    max_split: int
    ave_gap: float
    sd_gap: float
    mutation_rate: float
    sequence: str


@dataclass(frozen=True)
class SequenceSpec:
    base_id: str
    generate: int
    min_len: int
    max_len: int
    proportion: Composition
    repeats: tuple[Repeat, ...] = ()
    inserts: tuple[Insert, ...] = ()


@dataclass(frozen=True)
class Config:
    sequence_type: SequenceType
    id_padding: int
    seq_wrap: int | None
    seed: int | None
    sequences: tuple[SequenceSpec, ...]
    fastq: FastqSettings | None = None

    @property
    def molecule(self) -> str:
        return self.sequence_type.name

    @property
    def total_sequences(self) -> int:
        return sum(spec.generate for spec in self.sequences)

    def to_dict(self) -> dict[str, Any]:
        """Serialize to the JSON-compatible configuration format."""
        result = {
            "molecule": self.sequence_type.name,
            "id_padding": self.id_padding,
            "seq_wrap": self.seq_wrap if self.seq_wrap is not None else False,
            "seed": self.seed if self.seed is not None else False,
            "sequences": [
                {
                    "base_id": spec.base_id,
                    "generate": spec.generate,
                    "min_len": spec.min_len,
                    "max_len": spec.max_len,
                    "proportion": spec.proportion.to_dict(),
                    "repeats": [
                        {
                            "likelihood": repeat.likelihood,
                            "pattern": repeat.pattern,
                            "pattern_min_reps": repeat.pattern_min_reps,
                            "pattern_max_reps": repeat.pattern_max_reps,
                        }
                        for repeat in spec.repeats
                    ],
                    "inserts": [
                        {
                            "total": insert.total,
                            "min_split": insert.min_split,
                            "max_split": insert.max_split,
                            "ave_gap": insert.ave_gap,
                            "sd_gap": insert.sd_gap,
                            "mutation_rate": insert.mutation_rate,
                            "sequence": insert.sequence,
                        }
                        for insert in spec.inserts
                    ],
                }
                for spec in self.sequences
            ],
        }
        if self.fastq is not None:
            result["fastq"] = self.fastq.to_dict()
        return result
