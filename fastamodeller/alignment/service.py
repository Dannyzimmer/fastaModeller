"""Orchestration for synthetic alignment generation."""

from __future__ import annotations

import os
import random
import re
import shutil
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import IO

from ..annotation.builder import build_group_features
from ..annotation.gff3 import write_gff3
from ..annotation.gtf import write_gtf
from ..annotation.models import AnnotationFeature
from ..errors import ConfigError
from ..fastq.models import FastqSettings, default_fastq_settings
from ..fastq.service import FastqReadGenerator
from ..fastq.writer import FastqOutput
from ..generation.rng import batch_rng, resolve_seed
from ..generation.service import generate_to_files
from ..output.writers import (
    FastaEntry,
    format_fasta_entry,
    text_writer,
    write_lines,
)
from .assembler import assemble_query
from .fasta_catalog import FastaCatalog
from .fasta_stream import RegionRequest, iter_regions
from .gap_model import plan_gaps
from .models import AlignmentConfig, GroupSpec
from .region_selector import GroupRegion, select_regions
from .report import (
    AlignmentGroupReport,
    build_group_report,
    format_alignment_report,
)
from .rows import AlignedRow, GeneratedQuery, build_alignment_rows
from .variation import create_variation_plan

ProgressCallback = Callable[[int, int], None]


@dataclass(frozen=True)
class AlignmentResult:
    seed: int
    genome_path: Path | None
    sequences_path: Path | None
    aligned_dir: Path | None
    report_path: Path | None
    fastq_path: Path | None
    fastq_r2_path: Path | None
    gff_path: Path | None
    gtf_path: Path | None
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
        aligned_dir: Path | None = None,
        report_path: Path | IO[str] | None = None,
        fastq_output: Path | None = None,
        fastq_r2_output: Path | None = None,
        fastq_settings: FastqSettings | None = None,
        gff_output: Path | None = None,
        gtf_output: Path | None = None,
        include_reference: bool = True,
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
            if genome_output is not None and sequences_output == genome_output:
                raise ConfigError("The sequences output cannot overwrite the genome output")
        if isinstance(report_path, Path):
            if isinstance(sequences_output, Path) and report_path == sequences_output:
                raise ConfigError("The report output cannot overwrite the sequences output")
            if report_path == source_path:
                raise ConfigError("The report output cannot overwrite the genome input")
            if generated_path is not None and report_path == generated_path:
                raise ConfigError("The report output cannot overwrite the generated genome")
            if genome_output is not None and report_path == genome_output:
                raise ConfigError("The report output cannot overwrite the genome output")
        if aligned_dir is not None:
            aligned_dir = Path(aligned_dir)
            if aligned_dir == source_path:
                raise ConfigError("The aligned directory cannot be the genome file")
            if isinstance(sequences_output, Path) and aligned_dir == sequences_output:
                raise ConfigError("The aligned directory cannot be the sequences output")
            if generated_path is not None and aligned_dir == generated_path:
                raise ConfigError("The aligned directory cannot be the genome output")
            if genome_output is not None and aligned_dir == genome_output:
                raise ConfigError("The aligned directory cannot be the genome output")
        if gff_output is not None and gtf_output is not None and gff_output == gtf_output:
            raise ConfigError("GFF3 and GTF outputs must be different files")
        for path, label in ((gff_output, "GFF3"), (gtf_output, "GTF")):
            if path is None:
                continue
            if path == source_path:
                raise ConfigError(f"{label} output cannot overwrite the genome input")
            if isinstance(sequences_output, Path) and path == sequences_output:
                raise ConfigError(f"{label} output cannot overwrite the sequences output")
            if isinstance(report_path, Path) and path == report_path:
                raise ConfigError(f"{label} output cannot overwrite the report")
            if fastq_output is not None and path == fastq_output:
                raise ConfigError(f"{label} output cannot overwrite FASTQ R1")
            if fastq_r2_output is not None and path == fastq_r2_output:
                raise ConfigError(f"{label} output cannot overwrite FASTQ R2")
            if genome_output is not None and path == genome_output:
                raise ConfigError(f"{label} output cannot overwrite the genome output")

        annotation_features: list[AnnotationFeature] = []
        fastq_writer = None
        fastq_r2_writer = None
        fastq_generator = None
        fastq_committed = False
        if fastq_r2_output is not None and fastq_output is None:
            raise ConfigError("A FASTQ R2 output requires a FASTQ R1 output")
        if fastq_output is not None:
            settings = fastq_settings or self.config.fastq or default_fastq_settings()
            if not self.config.sequence_type.nucleic:
                raise ConfigError("FASTQ generation is only supported for DNA or RNA")
            if settings.paired_end and fastq_r2_output is None:
                raise ConfigError("Paired-end FASTQ requires both R1 and R2 outputs")
            if not settings.paired_end and fastq_r2_output is not None:
                raise ConfigError("FASTQ R2 output requires paired_end=true")
            for path, label in (
                (fastq_output, "FASTQ R1"),
                (fastq_r2_output, "FASTQ R2"),
            ):
                if path is None:
                    continue
                if path == source_path:
                    raise ConfigError(f"{label} cannot overwrite the genome input")
                if isinstance(sequences_output, Path) and path == sequences_output:
                    raise ConfigError(f"{label} cannot overwrite the sequences output")
                if isinstance(report_path, Path) and path == report_path:
                    raise ConfigError(f"{label} cannot overwrite the report")
                if genome_output is not None and path == genome_output:
                    raise ConfigError(f"{label} cannot overwrite the genome output")
            fastq_generator = FastqReadGenerator(settings, self.config.sequence_type)
            fastq_writer = FastqOutput(fastq_output, settings)
            if fastq_r2_output is not None:
                fastq_r2_writer = FastqOutput(fastq_r2_output, settings)
            try:
                fastq_writer.open()
                if fastq_r2_writer is not None:
                    fastq_r2_writer.open()
            except Exception:
                fastq_writer.abort()
                if fastq_r2_writer is not None:
                    fastq_r2_writer.abort()
                raise

        staging_dir: Path | None = None
        try:
            if aligned_dir is not None:
                aligned_dir = Path(aligned_dir)
                if aligned_dir.exists() and not aligned_dir.is_dir():
                    raise ConfigError(
                        f"Aligned output path is not a directory: {aligned_dir}"
                    )
                try:
                    aligned_dir.mkdir(parents=True, exist_ok=True)
                    staging_dir = Path(
                        tempfile.mkdtemp(prefix=".aligned-", dir=aligned_dir)
                    )
                except OSError as exc:
                    raise ConfigError(
                        f"Could not create aligned output directory '{aligned_dir}': {exc}"
                    ) from exc
        except Exception:
            if fastq_writer is not None:
                fastq_writer.abort()
            if fastq_r2_writer is not None:
                fastq_r2_writer.abort()
            if generated_path is not None:
                generated_path.unlink(missing_ok=True)
            raise

        try:
            catalog = FastaCatalog.scan(source_path)
            region_rng = batch_rng(self.seed, "alignment-regions")
            regions = select_regions(self.config.groups, catalog, region_rng)
        except Exception:
            if staging_dir is not None:
                shutil.rmtree(staging_dir, ignore_errors=True)
            if fastq_writer is not None:
                fastq_writer.abort()
            if fastq_r2_writer is not None:
                fastq_r2_writer.abort()
            if generated_path is not None:
                generated_path.unlink(missing_ok=True)
            raise
        region_by_group = {region.group_id: region for region in regions}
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
        group_indexes = {
            group.group_id: index for index, group in enumerate(self.config.groups)
        }
        group_rngs: dict[str, random.Random] = {
            group.group_id: batch_rng(self.seed, f"group:{group.group_id}")
            for group in self.config.groups
        }

        spools: dict[str, IO[str]] = {}
        reports: dict[str, AlignmentGroupReport] = {}
        aligned_files: list[tuple[Path, Path]] = []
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
                variation = create_variation_plan(
                    reference.sequence,
                    group,
                    group.proportion,
                    group_rngs[group.group_id],
                )
                rng = group_rngs[group.group_id]
                store_queries = staging_dir is not None or report_path is not None
                queries: list[GeneratedQuery] = []

                for sequence_index in range(group.count):
                    gaps = plan_gaps(
                        len(reference.sequence),
                        group,
                        group.proportion,
                        rng,
                    )
                    query = assemble_query(
                        reference.sequence,
                        variation,
                        gaps,
                        sequence_index,
                    )
                    identifier = self._identifier(group, sequence_index)
                    description = self._description(
                        group,
                        reference,
                        sequence_index,
                        query.observed_identity,
                        query.observed_gap_fraction,
                        query.length,
                    )
                    spools[group.group_id].write(
                        format_fasta_entry(
                            FastaEntry(
                                identifier=identifier,
                                sequence=query.sequence,
                                description=description,
                            ),
                            self.config.seq_wrap,
                        )
                    )
                    if store_queries:
                        queries.append(
                            GeneratedQuery(
                                sequence_index=sequence_index,
                                identifier=identifier,
                                description=description,
                                ungapped_sequence=query.sequence,
                                gap_plan=gaps,
                                observed_identity=query.observed_identity,
                                observed_gap_fraction=query.observed_gap_fraction,
                            )
                        )
                    if fastq_writer is not None and fastq_generator is not None:
                        read_rng = batch_rng(
                            self.seed,
                            f"fastq:{group.group_id}:{sequence_index}",
                        )
                        for read in fastq_generator.reads(
                            query.sequence,
                            identifier,
                            description,
                            group.proportion,
                            read_rng,
                        ):
                            if read.read_number == 2:
                                if fastq_r2_writer is None:
                                    raise ConfigError("Missing FASTQ R2 writer")
                                fastq_r2_writer.write(read)
                            else:
                                fastq_writer.write(read)
                    done += 1
                    if progress is not None:
                        progress(done, total)

                group_region = region_by_group[group.group_id]
                if gff_output is not None or gtf_output is not None:
                    annotation_features.extend(
                        build_group_features(group, group_region)
                    )
                if staging_dir is not None and aligned_dir is not None:
                    filename = self._aligned_filename(
                        group_indexes[group.group_id],
                        group.group_id,
                    )
                    staged_path = staging_dir / filename
                    reference_row = None
                    if include_reference:
                        reference_row = AlignedRow(
                            identifier=f"{group.group_id}_reference",
                            description=(
                                f"[group={group.group_id}] "
                                f"[locus={self._locus(group_region)}] "
                                "[reference=true]"
                            ),
                            sequence="",
                        )
                    with text_writer(staged_path) as output:
                        for row in build_alignment_rows(
                            reference.sequence,
                            variation,
                            queries,
                            reference_row=reference_row,
                        ):
                            output.write(
                                format_fasta_entry(
                                    FastaEntry(
                                        identifier=row.identifier,
                                        sequence=row.sequence,
                                        description=row.description,
                                    ),
                                    self.config.seq_wrap,
                                )
                            )
                    aligned_files.append((staged_path, aligned_dir / filename))

                if report_path is not None:
                    reports[group.group_id] = build_group_report(
                        group,
                        group_region,
                        reference.sequence,
                        variation,
                        queries,
                    )

            missing = [
                group.group_id
                for group in self.config.groups
                if group.group_id not in seen_groups
            ]
            if missing:
                raise ConfigError(
                    "Regions were not generated for groups: " + ", ".join(missing)
                )

            with text_writer(sequences_output) as output:
                for group in self.config.groups:
                    spool = spools[group.group_id]
                    spool.seek(0)
                    shutil.copyfileobj(spool, output)

            if report_path is not None:
                ordered_reports = [
                    reports[group.group_id] for group in self.config.groups
                ]
                write_lines(
                    format_alignment_report(self.seed, ordered_reports),
                    report_path,
                )

            if gff_output is not None:
                write_gff3(gff_output, annotation_features, catalog)
            if gtf_output is not None:
                write_gtf(gtf_output, annotation_features, catalog)

            if staging_dir is not None:
                for staged_path, final_path in aligned_files:
                    os.replace(staged_path, final_path)
                shutil.rmtree(staging_dir, ignore_errors=True)
                staging_dir = None

            if fastq_writer is not None:
                fastq_writer.commit()
                fastq_committed = True
            if fastq_r2_writer is not None:
                fastq_r2_writer.commit()
                fastq_committed = True

            if generated_temp is not None and genome_output is not None:
                os.replace(generated_temp, genome_output)
                generated_temp = None
        finally:
            if not fastq_committed:
                if fastq_writer is not None:
                    fastq_writer.abort()
                if fastq_r2_writer is not None:
                    fastq_r2_writer.abort()
            for spool in spools.values():
                spool.close()
            if staging_dir is not None:
                shutil.rmtree(staging_dir, ignore_errors=True)
            if generated_temp is not None:
                Path(generated_temp).unlink(missing_ok=True)

        return AlignmentResult(
            seed=self.seed,
            genome_path=genome_output if genome_output is not None else None,
            sequences_path=sequences_output if isinstance(sequences_output, Path) else None,
            aligned_dir=aligned_dir if staging_dir is None else None,
            report_path=report_path if isinstance(report_path, Path) else None,
            fastq_path=fastq_output,
            fastq_r2_path=fastq_r2_output,
            gff_path=gff_output,
            gtf_path=gtf_output,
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

    @staticmethod
    def _locus(region: GroupRegion) -> str:
        return f"{region.contig}:{region.start + 1}-{region.end}"

    def _identifier(self, group: GroupSpec, sequence_index: int) -> str:
        suffix = str(sequence_index + 1).rjust(self.config.id_padding, "0")
        return f"{group.group_id}_{suffix}"

    @staticmethod
    def _aligned_filename(index: int, group_id: str) -> str:
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", group_id).strip("._-") or "group"
        return f"{index + 1:03d}_{safe}.aligned.fa"

    def _description(
        self,
        group: GroupSpec,
        reference,
        sequence_index: int,
        observed_identity: float,
        observed_gap_fraction: float,
        length: int,
    ) -> str:
        locus = self._locus(
            GroupRegion(
                group_id=group.group_id,
                contig=reference.contig,
                start=reference.start,
                end=reference.end,
            )
        )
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
    aligned_dir: Path | None = None,
    report_path: Path | IO[str] | None = None,
    fastq_output: Path | None = None,
    fastq_r2_output: Path | None = None,
    fastq_settings: FastqSettings | None = None,
    gff_output: Path | None = None,
    gtf_output: Path | None = None,
    include_reference: bool = True,
    progress: ProgressCallback | None = None,
) -> AlignmentResult:
    return AlignmentService(config, seed=seed).generate(
        genome_input=genome_input,
        genome_output=genome_output,
        sequences_output=sequences_output,
        aligned_dir=aligned_dir,
        report_path=report_path,
        fastq_output=fastq_output,
        fastq_r2_output=fastq_r2_output,
        fastq_settings=fastq_settings,
        gff_output=gff_output,
        gtf_output=gtf_output,
        include_reference=include_reference,
        progress=progress,
    )
