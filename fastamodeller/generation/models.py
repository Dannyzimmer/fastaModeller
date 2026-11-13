"""Generated data models."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

from ..config.alphabets import SequenceType


@dataclass(frozen=True)
class RepeatOccurrence:
    spec_index: int
    pattern: str
    reps: int
    sequence: str


@dataclass(frozen=True)
class InsertOccurrence:
    spec_index: int
    sequence: str
    gaps: int
    mutations: int


@dataclass(frozen=True)
class SequenceRecord:
    base_id: str
    index: int
    sequence: str
    repeats: tuple[RepeatOccurrence, ...] = ()
    inserts: tuple[InsertOccurrence, ...] = ()


@dataclass(frozen=True)
class BatchReport:
    base_id: str
    sequence_num: int
    ave_len: float
    sd_len: float
    composition: Mapping[str, float]
    gc: float | None
    ambiguous_fraction: float
    inserts: Mapping[tuple[int, str, int, int], int]
    repeats: Mapping[tuple[int, str, int, str], int]
    total_inserts: int
    total_repeats: int
    total_mutations: int
    total_gaps: int


@dataclass(frozen=True)
class GenerationResult:
    seed: int
    reports: tuple[BatchReport, ...]
    sequence_type: SequenceType

    def report_for(self, base_id: str) -> BatchReport:
        for report in self.reports:
            if report.base_id == base_id:
                return report
        raise KeyError(base_id)
