"""Orchestration for synthetic alignment generation."""

from __future__ import annotations

import os
import random
import shutil
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import IO

from ..errors import ConfigError
from ..generation.rng import batch_rng, resolve_seed
from ..generation.service import generate_to_files
from ..output.writers import FastaEntry, format_fasta_entry, text_writer
from .assembler import assemble_query
from .fasta_catalog import FastaCatalog
from .fasta_stream import RegionRequest, iter_regions
from .gap_model import plan_gaps
from .models import AlignmentConfig, GroupSpec
from .region_selector import select_regions
from .variation import create_variation_plan

ProgressCallback = Callable[[int, int], None]


@dataclass(frozen=True)
class AlignmentResult:
    seed: int
    genome_path: Path | None
    sequences_path: Path | None
    total_sequences: int


class AlignmentService:
    """Generate reference-bound synthetic query sequences."""

    def __init__(self, config: AlignmentConfig, seed: int | None = None) -> None:
        self.config = config
        self.seed = resolve_seed(seed, config.seed)

    def generate(
        self,
        *,
        genome_input: Path | None = None,
        genome_output: Path | None = None,
        sequences_output: Path | IO[str] | None = None,
        progress: ProgressCallback | None = None,
    ) -> AlignmentResult:
        if sequences_output is None:
            raise ConfigError("A sequences output path is required")

        source_path, generated_path = self._prepare_genome(genome_input, genome_output)
        if isinstance(sequences_output, Path):
            if sequences_output == source_path:
                raise ConfigError("The sequences output cannot overwrite the genome input")
            if generated_path is not None and sequences_output == generated_path:
                raise ConfigError(
                    "The sequences output cannot overwrite the generated genome"
                )

        catalog = FastaCatalog.scan(source_path)
        region_rng = batch_rng(self.seed, "alignment-regions")
        regions = select_regions(self.config.groups, catalog, region_rng)
        requests = [
            RegionRequest(
                key=region.group_id,
                contig=region.contig,
                start=region.start,
                end=region.end,
            )
            for region in regions
        ]

        group_specs = {group.group_id: group for group in self.config.groups}
        group_rngs: dict[str, random.Random] = {
            group.group_id: batch_rng(self.seed, f"group:{group.group_id}")
            for group in self.config.groups
        }

        spools: dict[str, IO[str]] = {}
        done = 0
        total = self.config.total_sequences
        seen_groups: set[str] = set()
        generated_temp = generated_path if generated_path is not None else None

        try:
            for group in self.config.groups:
                spools[group.group_id] = tempfile.TemporaryFile(
                    mode="w+",
                    encoding="utf-8",
                    newline="\n",
                )

            for reference in iter_regions(
                source_path, requests, self.config.sequence_type
            ):
                group = group_specs[reference.key]
                seen_groups.add(group.group_id)
                plan = create_variation_plan(
                    reference.sequence,
                    group,
                    group.proportion,
                    group_rngs[group.group_id],
                )
                rng = group_rngs[group.group_id]
                for sequence_index in range(group.count):
                    gaps = plan_gaps(
                        len(reference.sequence),
                        group,
                        group.proportion,
                        rng,
                    )
                    query = assemble_query(
                        reference.sequence,
                        plan,
                        gaps,
                        sequence_index,
                    )
                    entry = FastaEntry(
                        identifier=self._identifier(group, sequence_index),
                        sequence=query.sequence,
                        description=self._description(
                            group,
                            reference,
                            sequence_index,
                            query.observed_identity,
                            query.observed_gap_fraction,
                            query.length,
                        ),
                    )
                    spools[group.group_id].write(
                        format_fasta_entry(entry, self.config.seq_wrap)
                    )
                    done += 1
                    if progress is not None:
                        progress(done, total)

            missing = [group.group_id for group in self.config.groups if group.group_id not in seen_groups]
            if missing:
                raise ConfigError(
                    "Regions were not generated for groups: " + ", ".join(missing)
                )

            with text_writer(sequences_output) as output:
                for group in self.config.groups:
                    spool = spools[group.group_id]
                    spool.seek(0)
                    shutil.copyfileobj(spool, output)

            if generated_temp is not None and genome_output is not None:
                os.replace(generated_temp, genome_output)
                generated_temp = None
        finally:
            for spool in spools.values():
                spool.close()
            if generated_temp is not None:
                Path(generated_temp).unlink(missing_ok=True)

        return AlignmentResult(
            seed=self.seed,
            genome_path=genome_output if genome_output is not None else None,
            sequences_path=sequences_output if isinstance(sequences_output, Path) else None,
            total_sequences=total,
        )

    def _prepare_genome(
        self,
        genome_input: Path | None,
        genome_output: Path | None,
    ) -> tuple[Path, Path | None]:
        if genome_input is not None:
            if genome_output is not None:
                raise ConfigError(
                    "genome_output can only be used when the genome is generated"
                )
            return genome_input, None

        if self.config.genome is None:
            raise ConfigError(
                "No genome was provided and the configuration does not generate one"
            )
        if not self.config.genome.generated:
            if genome_output is not None:
                raise ConfigError(
                    "genome_output can only be used when the genome is generated"
                )
            if self.config.genome.path is None:
                raise ConfigError("The genome FASTA path is missing")
            return self.config.genome.path, None

        if genome_output is None:
            raise ConfigError(
                "genome_output is required when the configuration generates a genome"
            )
        genome_output.parent.mkdir(parents=True, exist_ok=True)
        descriptor, temporary_name = tempfile.mkstemp(
            dir=genome_output.parent,
            prefix=f".{genome_output.name}.",
            suffix=".tmp",
        )
        os.close(descriptor)
        temporary_path = Path(temporary_name)
        try:
            generate_to_files(
                self.config.genome_config(),
                seed=self.seed,
                fasta_path=temporary_path,
            )
        except Exception:
            temporary_path.unlink(missing_ok=True)
            raise
        return temporary_path, temporary_path

    def _identifier(self, group: GroupSpec, sequence_index: int) -> str:
        suffix = str(sequence_index + 1).rjust(self.config.id_padding, "0")
        return f"{group.group_id}_{suffix}"

    def _description(
        self,
        group: GroupSpec,
        reference,
        sequence_index: int,
        observed_identity: float,
        observed_gap_fraction: float,
        length: int,
    ) -> str:
        locus = f"{reference.contig}:{reference.start + 1}-{reference.end}"
        return " ".join(
            [
                f"[group={group.group_id}]",
                f"[locus={locus}]",
                f"[sequence={sequence_index + 1}]",
                f"[identity_target={group.identity:.4f}]",
                f"[identity_observed={observed_identity:.4f}]",
                f"[gap_rate_target={group.gap_rate:.4f}]",
                f"[gap_rate_observed={observed_gap_fraction:.4f}]",
                f"[variable_positions={group.variable_positions:.4f}]",
                f"[length={length}]",
            ]
        )


def generate_alignments(
    config: AlignmentConfig,
    *,
    seed: int | None = None,
    genome_input: Path | None = None,
    genome_output: Path | None = None,
    sequences_output: Path | IO[str] | None = None,
    progress: ProgressCallback | None = None,
) -> AlignmentResult:
    return AlignmentService(config, seed=seed).generate(
        genome_input=genome_input,
        genome_output=genome_output,
        sequences_output=sequences_output,
        progress=progress,
    )
