"""Generation orchestration."""

from __future__ import annotations

import random
from collections.abc import Callable
from pathlib import Path
from typing import IO

from ..config.models import Config, Insert, SequenceSpec
from ..errors import GenerationError
from ..output.writers import format_fasta_record, text_writer, write_config, write_lines
from ..reporting.formatter import format_report
from ..reporting.stats import BatchStats
from .assembler import insert_blocks
from .inserts import generate_insert
from .models import GenerationResult, InsertOccurrence, SequenceRecord
from .mutation import UniformMutationModel
from .random_sequence import RandomSequenceGenerator
from .repeats import generate_repeats
from .rng import batch_rng, resolve_seed

RecordCallback = Callable[[SequenceRecord], None]
ProgressCallback = Callable[[int, int], None]


class GenerationService:
    """Generate all configured batches using injected sequence components."""

    def __init__(self, config: Config, seed: int | None = None) -> None:
        self.config = config
        self.seed = resolve_seed(seed, config.seed)

    def generate(
        self,
        on_record: RecordCallback | None = None,
        progress: ProgressCallback | None = None,
    ) -> GenerationResult:
        reports = []
        total = self.config.total_sequences
        done = 0

        for spec in self.config.sequences:
            rng = batch_rng(self.seed, spec.base_id)
            sampler = RandomSequenceGenerator(spec.proportion)
            mutation_model = UniformMutationModel(spec.proportion)
            assignments = _insert_assignments(spec, rng)
            stats = BatchStats(spec, self.config.sequence_type)

            for index in range(1, spec.generate + 1):
                record = self._generate_record(
                    spec=spec,
                    index=index,
                    rng=rng,
                    sampler=sampler,
                    mutation_model=mutation_model,
                    insert_spec_indices=assignments[index - 1],
                )
                stats.add(record)
                if on_record is not None:
                    on_record(record)
                done += 1
                if progress is not None:
                    progress(done, total)

            reports.append(stats.finalize())

        return GenerationResult(
            seed=self.seed,
            reports=tuple(reports),
            sequence_type=self.config.sequence_type,
        )

    def _generate_record(
        self,
        *,
        spec: SequenceSpec,
        index: int,
        rng: random.Random,
        sampler: RandomSequenceGenerator,
        mutation_model: UniformMutationModel,
        insert_spec_indices: list[int],
    ) -> SequenceRecord:
        repeats = generate_repeats(spec.repeats, rng)
        inserts = tuple(
            _make_insert_occurrence(
                spec_index=spec_index,
                insert=spec.inserts[spec_index],
                spec=spec,
                mutation_model=mutation_model,
                rng=rng,
            )
            for spec_index in insert_spec_indices
        )

        blocks = [occurrence.sequence for occurrence in repeats if occurrence.sequence]
        blocks.extend(occurrence.sequence for occurrence in inserts if occurrence.sequence)
        added_length = sum(len(block) for block in blocks)
        if added_length > spec.max_len:
            raise GenerationError(
                f"Batch '{spec.base_id}' sequence {index}: repeats and inserts add "
                f"{added_length} residues, which exceeds max_len={spec.max_len}"
            )

        lower_bound = max(spec.min_len, added_length)
        target_length = rng.randint(lower_bound, spec.max_len)
        filler = sampler.generate(rng, target_length - added_length)
        sequence = insert_blocks(filler, blocks, rng)

        return SequenceRecord(
            base_id=spec.base_id,
            index=index,
            sequence=sequence,
            repeats=repeats,
            inserts=inserts,
        )


def _make_insert_occurrence(
    *,
    spec_index: int,
    insert: Insert,
    spec: SequenceSpec,
    mutation_model: UniformMutationModel,
    rng: random.Random,
) -> InsertOccurrence:
    result = generate_insert(insert, spec.proportion, mutation_model, rng)
    return InsertOccurrence(
        spec_index=spec_index,
        sequence=result.sequence,
        gaps=result.gaps,
        mutations=result.mutations,
    )


def _insert_assignments(spec: SequenceSpec, rng: random.Random) -> list[list[int]]:
    """Distribute every insert copy across the generated sequences.

    Each insert is balanced round-robin, so ``total`` is a guaranteed count and
    no generated copy is silently discarded.
    """
    if spec.generate <= 0:
        return []
    assignments: list[list[int]] = [[] for _ in range(spec.generate)]
    for spec_index, insert in enumerate(spec.inserts):
        if insert.total <= 0:
            continue
        base, remainder = divmod(insert.total, spec.generate)
        counts = [base] * spec.generate
        if remainder:
            for sequence_index in rng.sample(range(spec.generate), remainder):
                counts[sequence_index] += 1
        for sequence_index, count in enumerate(counts):
            assignments[sequence_index].extend([spec_index] * count)
    return assignments


def generate_to_files(
    config: Config,
    *,
    seed: int | None = None,
    fasta_path: Path | str | IO[str] | None = None,
    report_path: Path | str | IO[str] | None = None,
    config_path: Path | str | IO[str] | None = None,
    progress: ProgressCallback | None = None,
) -> GenerationResult | None:
    """Generate outputs from *config*.

    When only ``config_path`` is requested, generation is skipped. Otherwise
    sequences are streamed to ``fasta_path`` (if any), statistics are
    accumulated incrementally, and the report/config are written at the end.
    """
    if config_path is not None and fasta_path is None and report_path is None:
        write_config(config, config_path)
        return None

    service = GenerationService(config, seed=seed)
    if fasta_path is None:
        result = service.generate(progress=progress)
    else:
        with text_writer(fasta_path) as file:
            def write_record(record: SequenceRecord) -> None:
                file.write(
                    format_fasta_record(
                        record,
                        padding=config.id_padding,
                        wrap=config.seq_wrap,
                    )
                )

            result = service.generate(on_record=write_record, progress=progress)

    if report_path is not None:
        write_lines(format_report(result), report_path)
    if config_path is not None:
        write_config(config, config_path)
    return result
