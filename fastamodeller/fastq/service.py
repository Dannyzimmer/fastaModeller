"""Generate FASTQ reads from source sequences."""

from __future__ import annotations

import random
from collections.abc import Iterator

from ..config.alphabets import SequenceType
from ..config.composition import Composition
from ..errors import GenerationError
from .errors import apply_quality_errors
from .models import FastqRecord, FastqSettings, InsertSize
from .quality import quality_model
from .sequence import reverse_complement


class FastqReadGenerator:
    """Convert source sequences into single-end or paired-end reads."""

    def __init__(self, settings: FastqSettings, sequence_type: SequenceType) -> None:
        if not sequence_type.nucleic:
            raise GenerationError("FASTQ generation is only supported for DNA or RNA")
        if settings.adapter_3prime is not None and settings.read_length is None:
            raise GenerationError("cycles/read_length is required when using an adapter")
        self.settings = settings
        self.sequence_type = sequence_type
        self._quality = quality_model(settings.quality)

    def reads(
        self,
        sequence: str,
        identifier: str,
        description: str,
        composition: Composition,
        rng: random.Random,
    ) -> Iterator[FastqRecord]:
        if not sequence:
            raise GenerationError("Cannot create FASTQ reads from an empty sequence")
        if self.settings.paired_end:
            yield from self._paired_reads(
                sequence, identifier, description, composition, rng
            )
        else:
            yield from self._single_reads(
                sequence, identifier, description, composition, rng
            )

    def _single_reads(
        self,
        sequence: str,
        identifier: str,
        description: str,
        composition: Composition,
        rng: random.Random,
    ) -> Iterator[FastqRecord]:
        read_length = self.settings.read_length
        if read_length is None:
            segments = [(0, sequence)]
        else:
            segments = [
                (offset, sequence[offset : offset + read_length])
                for offset in range(0, len(sequence), read_length)
            ]

        multiple = len(segments) > 1
        for index, (offset, segment) in enumerate(segments, start=1):
            read_identifier = (
                f"{identifier}_read{index}" if multiple else identifier
            )
            read_description = description
            if multiple:
                read_description = (
                    f"{read_description} [read={index}] [offset={offset}]".strip()
                )
            adapter_tail = ""
            if (
                read_length is not None
                and len(segment) < read_length
                and self.settings.adapter_3prime is not None
            ):
                adapter_tail = self._adapter_prefix(
                    read_length - len(segment),
                    reverse=False,
                )
            yield self._make_record(
                segment,
                adapter_tail,
                read_identifier,
                read_description,
                composition,
                rng,
            )

    def _paired_reads(
        self,
        sequence: str,
        identifier: str,
        description: str,
        composition: Composition,
        rng: random.Random,
    ) -> Iterator[FastqRecord]:
        settings = self.settings
        if settings.read_length is None:
            raise GenerationError("read_length is required for paired-end FASTQ")
        read_length = settings.read_length

        for pair_index in range(1, settings.pairs_per_sequence + 1):
            insert_length = self._sample_insert(settings.insert_size, rng)
            insert_length = min(insert_length, len(sequence))
            if insert_length < 1:
                raise GenerationError("Paired-end fragments must be non-empty")
            start = rng.randint(0, len(sequence) - insert_length)
            fragment = sequence[start : start + insert_length]
            if insert_length >= read_length:
                reads = (
                    (fragment[:read_length], ""),
                    (reverse_complement(fragment[-read_length:], self.sequence_type), ""),
                )
            else:
                fill = read_length - insert_length
                adapter_r1 = self._adapter_prefix(fill, reverse=False)
                adapter_r2 = self._adapter_prefix(fill, reverse=True)
                reads = (
                    (fragment, adapter_r1),
                    (reverse_complement(fragment, self.sequence_type), adapter_r2),
                )

            pair_identifier = (
                identifier
                if settings.pairs_per_sequence == 1
                else f"{identifier}_pair{pair_index:03d}"
            )
            for read_number, (core, adapter_tail) in enumerate(reads, start=1):
                read_description = (
                    f"{description} [pair={pair_index}] "
                    f"[fragment_start={start}] "
                    f"[fragment_end={start + insert_length}] "
                    f"[read={read_number}]"
                ).strip()
                yield self._make_record(
                    core,
                    adapter_tail,
                    f"{pair_identifier}/{read_number}",
                    read_description,
                    composition,
                    rng,
                    read_number=read_number,
                )

    def _adapter_prefix(self, needed: int, *, reverse: bool) -> str:
        if needed <= 0:
            return ""
        adapter = self.settings.adapter_3prime
        if adapter is None:
            raise GenerationError(
                "Cannot complete sequencing cycles: insert is shorter than read_length "
                "and adapter_3prime is not configured"
            )
        adapter = self.sequence_type.normalize(adapter)
        self.sequence_type.validate(adapter, context="fastq.adapter_3prime")
        if needed > len(adapter):
            raise GenerationError(
                f"adapter_3prime is too short: need {needed} bases, "
                f"adapter length is {len(adapter)}"
            )
        if reverse:
            return reverse_complement(adapter, self.sequence_type)[:needed]
        return adapter[:needed]

    def _make_record(
        self,
        core: str,
        adapter_tail: str,
        identifier: str,
        description: str,
        composition: Composition,
        rng: random.Random,
        read_number: int = 1,
    ) -> FastqRecord:
        total_length = len(core) + len(adapter_tail)
        scores = self._quality.scores(rng, total_length)
        if self.settings.simulate_errors:
            result = apply_quality_errors(
                core,
                scores[: len(core)],
                composition,
                rng,
            )
            core = result.sequence
            description = f"{description} [simulated_errors=true]".strip()
        if self.settings.read_length is not None:
            description = f"{description} [cycles={total_length}]".strip()
        if adapter_tail:
            description = f"{description} [adapter_readthrough=true]".strip()
        return FastqRecord(
            identifier=identifier,
            sequence=core + adapter_tail,
            quality_scores=tuple(scores),
            description=description,
            read_number=read_number,
        )

    @staticmethod
    def _sample_insert(insert_size: InsertSize | None, rng: random.Random) -> int:
        if insert_size is None:
            raise GenerationError("insert_size is required for paired-end FASTQ")
        minimum = insert_size.minimum
        maximum = insert_size.maximum
        if minimum == maximum:
            return minimum
        normalized = (insert_size.mean - minimum) / (maximum - minimum)
        normalized = min(1.0, max(0.0, normalized))
        if normalized == 0:
            return minimum
        if normalized == 1:
            return maximum
        concentration = 8.0
        alpha = max(0.01, normalized * concentration)
        beta = max(0.01, (1.0 - normalized) * concentration)
        value = minimum + round((maximum - minimum) * rng.betavariate(alpha, beta))
        return max(minimum, min(maximum, int(value)))
