"""Incremental report statistics."""

from __future__ import annotations

from collections import Counter
from math import sqrt

from ..config.alphabets import SequenceType
from ..config.models import SequenceSpec
from ..generation.models import BatchReport, SequenceRecord


class BatchStats:
    """Accumulate statistics for one batch without retaining sequences."""

    def __init__(self, spec: SequenceSpec, sequence_type: SequenceType) -> None:
        self._spec = spec
        self._type = sequence_type
        self._composition: Counter[str] = Counter()
        self._inserts: Counter[tuple[int, str, int, int]] = Counter()
        self._repeats: Counter[tuple[int, str, int, str]] = Counter()
        self._sequence_num = 0
        self._total_len = 0
        self._total_sq = 0
        self._gc = 0
        self._gc_denominator = 0
        self._ambiguous = 0
        self._total_mutations = 0
        self._total_gaps = 0

    def add(self, record: SequenceRecord) -> None:
        sequence = record.sequence
        length = len(sequence)
        self._sequence_num += 1
        self._total_len += length
        self._total_sq += length * length
        self._composition.update(sequence)

        for symbol in sequence:
            if symbol in self._type.gc_symbols:
                self._gc += 1
            if symbol in self._type.gc_denominator:
                self._gc_denominator += 1
            if symbol in self._type.ambiguous:
                self._ambiguous += 1

        for repeat in record.repeats:
            self._repeats[
                (
                    repeat.spec_index,
                    repeat.pattern,
                    repeat.reps,
                    repeat.sequence,
                )
            ] += 1
        for insert in record.inserts:
            self._inserts[
                (
                    insert.spec_index,
                    insert.sequence,
                    insert.gaps,
                    insert.mutations,
                )
            ] += 1
            self._total_mutations += insert.mutations
            self._total_gaps += insert.gaps

    def finalize(self) -> BatchReport:
        sequence_num = self._sequence_num
        if sequence_num:
            ave_len = self._total_len / sequence_num
        else:
            ave_len = 0.0
        if sequence_num > 1:
            variance = (
                self._total_sq - (self._total_len * self._total_len / sequence_num)
            ) / (sequence_num - 1)
            sd_len = sqrt(max(0.0, variance))
        else:
            sd_len = 0.0

        if self._total_len:
            composition = {
                symbol: count / self._total_len
                for symbol, count in self._composition.items()
            }
            ambiguous_fraction = self._ambiguous / self._total_len
        else:
            composition = {}
            ambiguous_fraction = 0.0

        if self._type.nucleic:
            gc = self._gc / self._gc_denominator if self._gc_denominator else 0.0
        else:
            gc = None

        return BatchReport(
            base_id=self._spec.base_id,
            sequence_num=sequence_num,
            ave_len=ave_len,
            sd_len=sd_len,
            composition=composition,
            gc=gc,
            ambiguous_fraction=ambiguous_fraction,
            inserts=dict(self._inserts),
            repeats=dict(self._repeats),
            total_inserts=sum(self._inserts.values()),
            total_repeats=sum(self._repeats.values()),
            total_mutations=self._total_mutations,
            total_gaps=self._total_gaps,
        )
