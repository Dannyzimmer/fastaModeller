"""Command-line interface."""

from __future__ import annotations

import json
import sys
from contextlib import ExitStack
from importlib.resources import files
from pathlib import Path
from typing import TextIO

import click

from . import __version__
from .alignment.fasta_catalog import FastaCatalog
from .alignment.fasta_stream import iter_fasta_records
from .alignment.loader import AlignmentConfigLoader
from .alignment.service import generate_alignments
from .annotation.service import AnnotationService
from .config.alphabets import get_sequence_type
from .config.composition import Composition
from .config.loader import ConfigLoader
from .errors import ConfigError, FastaModellerError
from .fastq.models import FastqSettings, default_fastq_settings
from .fastq.service import FastqReadGenerator
from .fastq.validation import parse_fastq_settings
from .fastq.writer import FastqOutput
from .generation.rng import batch_rng, resolve_seed
from .generation.service import generate_to_files
from .reporting.formatter import format_report


@click.group()
@click.version_option(version=__version__, message="fastaModeller v%(version)s")
def cli() -> None:
    """Generate random FASTA sequences from JSON configuration files."""


def _warn_if_simulated_errors(settings: FastqSettings | None) -> None:
    if settings is not None and settings.simulate_errors:
        click.echo(
            "WARNING: FASTQ contains simulated sequencing errors; "
            "FASTA, genome and aligned outputs remain error-free.",
            err=True,
        )


@cli.command("generate")
@click.argument("config_path", type=click.File("r", encoding="utf-8"))
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write the FASTA to this file instead of stdout.",
)
@click.option(
    "-r",
    "--report",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write a generation report to this file.",
)
@click.option(
    "-R",
    "--only-report",
    is_flag=True,
    default=False,
    help="Print only the report to stdout.",
)
@click.option(
    "--fastq-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write single-end or paired-end R1 reads to this FASTQ file.",
)
@click.option(
    "--fastq-r2-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write paired-end R2 reads to this FASTQ file.",
)
@click.option("-s", "--seed", type=int, default=None, help="Override the configuration seed.")
@click.option("-q", "--quiet", is_flag=True, default=False, help="Do not print the seed notice.")
@click.option("--progress", is_flag=True, default=False, help="Emit progress lines to stderr.")
def generate(
    config_path: TextIO,
    output: Path | None,
    report: Path | None,
    only_report: bool,
    fastq_out: Path | None,
    fastq_r2_out: Path | None,
    seed: int | None,
    quiet: bool,
    progress: bool,
) -> None:
    """Generate a FASTA file from CONFIG_PATH (use '-' for stdin)."""
    if report is not None and only_report:
        raise click.UsageError("--report and --only-report cannot be used together")
    if only_report and fastq_out is not None:
        raise click.UsageError("--only-report cannot be used with --fastq-out")

    try:
        config = ConfigLoader(config_path).load()
        fastq_settings = (
            config.fastq or default_fastq_settings()
            if fastq_out is not None
            else None
        )
        _warn_if_simulated_errors(fastq_settings)
        progress_callback = _progress_callback(progress)
        if progress_callback is not None:
            click.echo("PHASE\tgenerating_sequences", err=True)
        if only_report:
            result = generate_to_files(
                config, seed=seed, progress=progress_callback
            )
            assert result is not None
            for line in format_report(result):
                click.echo(line)
            click.echo("")
            if not quiet:
                click.echo(f"Seed: {result.seed}", err=True)
            return

        fasta_target = output if output is not None else sys.stdout
        result = generate_to_files(
            config,
            seed=seed,
            fasta_path=fasta_target,
            fastq_path=fastq_out,
            fastq_r2_path=fastq_r2_out,
            fastq_settings=fastq_settings,
            report_path=report,
            progress=progress_callback,
        )
        if result is not None and not quiet:
            click.echo(f"Seed: {result.seed}", err=True)
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc


@cli.command("validate")
@click.argument("config_path", type=click.File("r", encoding="utf-8"))
def validate(config_path: TextIO) -> None:
    """Validate CONFIG_PATH without generating sequences (use '-' for stdin)."""
    try:
        config = ConfigLoader(config_path).load()
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"Configuration is valid: molecule={config.molecule}, "
        f"batches={len(config.sequences)}, sequences={config.total_sequences}"
    )


@cli.command("catalog")
@click.argument(
    "genome",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option("--json", "as_json", is_flag=True, default=False, help="Output JSON.")
def catalog(genome: Path, as_json: bool) -> None:
    """List contig names and lengths from a FASTA genome or proteome."""
    try:
        catalog_data = FastaCatalog.scan(genome, allow_empty=True)
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc

    if as_json:
        click.echo(json.dumps(catalog_data.to_dict(), indent=2, ensure_ascii=False))
        return

    click.echo("name\tlength")
    for contig in catalog_data.contigs:
        click.echo(f"{contig.name}\t{contig.length}")


@cli.command("alignments")
@click.argument("config_path", type=click.File("r", encoding="utf-8"))
@click.option(
    "--genome-input",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Use this genome/proteome FASTA instead of generating one.",
)
@click.option(
    "--genome-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write the generated genome/proteome to this file.",
)
@click.option(
    "--sequences-out",
    type=click.Path(dir_okay=False, path_type=Path),
    required=True,
    help="Write the generated query sequences to this file.",
)
@click.option(
    "--aligned-dir",
    type=click.Path(file_okay=False, path_type=Path),
    help="Write one gapped FASTA per group in this directory.",
)
@click.option(
    "--report",
    type=click.Path(dir_okay=False, path_type=Path, allow_dash=True),
    help="Write the tabular alignment report to this file ('-' for stdout).",
)
@click.option(
    "--no-reference",
    is_flag=True,
    default=False,
    help="Omit the reference row from aligned FASTA files.",
)
@click.option(
    "--gff-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write GFF3 annotations for alignment group loci.",
)
@click.option(
    "--gtf-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write GTF annotations for alignment group loci.",
)
@click.option(
    "--fastq-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write single-end or paired-end R1 query reads to this FASTQ file.",
)
@click.option(
    "--fastq-r2-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write paired-end R2 query reads to this FASTQ file.",
)
@click.option("-s", "--seed", type=int, default=None, help="Override the configuration seed.")
@click.option("-q", "--quiet", is_flag=True, default=False, help="Do not print the seed notice.")
@click.option("--progress", is_flag=True, default=False, help="Emit progress lines to stderr.")
def alignments(
    config_path: TextIO,
    genome_input: Path | None,
    genome_out: Path | None,
    sequences_out: Path,
    aligned_dir: Path | None,
    report: Path | None,
    no_reference: bool,
    gff_out: Path | None,
    gtf_out: Path | None,
    fastq_out: Path | None,
    fastq_r2_out: Path | None,
    seed: int | None,
    quiet: bool,
    progress: bool,
) -> None:
    """Generate synthetic sequences against a genome/proteome."""
    try:
        config = AlignmentConfigLoader(config_path).load()
        report_target = sys.stdout if report is not None and str(report) == "-" else report
        fastq_settings = (
            config.fastq or default_fastq_settings()
            if fastq_out is not None
            else None
        )
        _warn_if_simulated_errors(fastq_settings)
        progress_callback = _progress_callback(progress)
        if progress_callback is not None:
            click.echo("PHASE\tpreparing_reference", err=True)
            phase = {"value": "preparing_reference"}

            def alignment_progress(done: int, total: int) -> None:
                if phase["value"] != "generating_queries":
                    phase["value"] = "generating_queries"
                    click.echo("PHASE\tgenerating_queries", err=True)
                progress_callback(done, total)

            alignment_callback = alignment_progress
        else:
            alignment_callback = None
        result = generate_alignments(
            config,
            seed=seed,
            genome_input=genome_input,
            genome_output=genome_out,
            sequences_output=sequences_out,
            aligned_dir=aligned_dir,
            report_path=report_target,
            fastq_output=fastq_out,
            fastq_r2_output=fastq_r2_out,
            fastq_settings=fastq_settings,
            gff_output=gff_out,
            gtf_output=gtf_out,
            include_reference=not no_reference,
            progress=alignment_callback,
        )
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc
    if not quiet:
        click.echo(f"Seed: {result.seed}", err=True)


@cli.command("validate-alignments")
@click.argument("config_path", type=click.File("r", encoding="utf-8"))
def validate_alignments(config_path: TextIO) -> None:
    """Validate an alignment configuration without generating sequences."""
    try:
        config = AlignmentConfigLoader(config_path).load()
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"Alignment configuration is valid: molecule={config.molecule}, "
        f"groups={len(config.groups)}, sequences={config.total_sequences}"
    )


@cli.command("annotate")
@click.argument("config_path", type=click.File("r", encoding="utf-8"))
@click.option(
    "--genome-input",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Genome/proteome FASTA. Defaults to config.genome.path when source=fasta.",
)
@click.option(
    "--gff-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write reference GFF3 annotations.",
)
@click.option(
    "--gtf-out",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Write reference GTF annotations.",
)
@click.option("-s", "--seed", type=int, default=None, help="Override the configuration seed.")
@click.option("-q", "--quiet", is_flag=True, default=False, help="Do not print the seed notice.")
def annotate(
    config_path: TextIO,
    genome_input: Path | None,
    gff_out: Path | None,
    gtf_out: Path | None,
    seed: int | None,
    quiet: bool,
) -> None:
    """Write reference GFF3/GTF annotations without generating queries."""
    if gff_out is None and gtf_out is None:
        raise click.UsageError("At least one of --gff-out or --gtf-out is required")
    try:
        config = AlignmentConfigLoader(config_path).load()
        genome_path = genome_input
        if genome_path is None:
            if (
                config.genome is None
                or config.genome.generated
                or config.genome.path is None
            ):
                raise ConfigError(
                    "annotate requires --genome-input or a genome.path in the config"
                )
            genome_path = config.genome.path
        result = AnnotationService(config, genome_path, seed=seed).annotate(
            gff_output=gff_out,
            gtf_output=gtf_out,
        )
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc
    if not quiet:
        click.echo(f"Seed: {result.seed}", err=True)


@cli.command("fastq")
@click.argument("input_path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-o", "--output", required=True, type=click.Path(dir_okay=False, path_type=Path))
@click.option("--r2-out", type=click.Path(dir_okay=False, path_type=Path))
@click.option(
    "--fastq-config",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="JSON file containing FASTQ quality/read settings.",
)
@click.option(
    "--molecule",
    type=click.Choice(["dna", "rna"], case_sensitive=False),
    default="dna",
    show_default=True,
)
@click.option("-s", "--seed", type=int, default=None)
def fastq_command(
    input_path: Path,
    output: Path,
    r2_out: Path | None,
    fastq_config: Path | None,
    molecule: str,
    seed: int | None,
) -> None:
    """Convert FASTA records to single-end or paired-end FASTQ."""
    try:
        sequence_type = get_sequence_type(molecule)
        settings = _load_fastq_settings(fastq_config, sequence_type)
        if settings.paired_end and r2_out is None:
            raise ConfigError("Paired-end FASTQ requires --r2-out")
        if not settings.paired_end and r2_out is not None:
            raise ConfigError("--r2-out requires paired_end=true")
        if output == input_path:
            raise ConfigError("FASTQ output cannot overwrite the input FASTA")
        if r2_out is not None and r2_out == input_path:
            raise ConfigError("FASTQ R2 output cannot overwrite the input FASTA")
        if r2_out is not None and r2_out == output:
            raise ConfigError("FASTQ R1 and R2 outputs must be different files")
        generator = FastqReadGenerator(settings, sequence_type)
        composition = Composition(sequence_type.default_weights())
        selected_seed = resolve_seed(seed, None)
        _warn_if_simulated_errors(settings)
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc

    try:
        with ExitStack() as stack:
            writer = stack.enter_context(FastqOutput(output, settings))
            r2_writer = (
                stack.enter_context(FastqOutput(r2_out, settings))
                if r2_out is not None
                else None
            )
            for record in iter_fasta_records(input_path, sequence_type):
                rng = batch_rng(selected_seed, f"fastq:{record.identifier}")
                for read in generator.reads(
                    record.sequence,
                    record.identifier,
                    record.description,
                    composition,
                    rng,
                ):
                    if read.read_number == 2:
                        if r2_writer is None:
                            raise ConfigError("Missing FASTQ R2 writer")
                        r2_writer.write(read)
                    else:
                        writer.write(read)
    except FastaModellerError as exc:
        raise click.ClickException(str(exc)) from exc


@cli.command("template")
@click.argument("directory", type=click.Path(exists=True, file_okay=False, path_type=Path))
def template(directory: Path) -> None:
    """Create a configuration template in DIRECTORY."""
    _write_template("config_template.json", directory / "fasta_config.json")


@cli.command("template-alignments")
@click.argument("directory", type=click.Path(exists=True, file_okay=False, path_type=Path))
def template_alignments(directory: Path) -> None:
    """Create an alignment configuration template in DIRECTORY."""
    _write_template(
        "alignment_config_template.json",
        directory / "alignment_config.json",
    )


def _progress_callback(enabled: bool):
    if not enabled:
        return None

    last = [0]

    def report(done: int, total: int) -> None:
        step = max(1, total // 100) if total else 1
        if done >= total or done - last[0] >= step:
            click.echo(f"PROGRESS\t{done}\t{total}", err=True)
            last[0] = done

    return report


def _load_fastq_settings(path: Path | None, sequence_type) -> FastqSettings:
    if path is None:
        return default_fastq_settings()
    try:
        with path.open("r", encoding="utf-8") as file:
            raw = json.load(file)
    except json.JSONDecodeError as exc:
        raise ConfigError(
            f"Invalid FASTQ config JSON at line {exc.lineno}, column {exc.colno}: {exc.msg}"
        ) from exc
    except OSError as exc:
        raise ConfigError(f"Could not read FASTQ config '{path}': {exc}") from exc
    if isinstance(raw, dict) and "fastq" in raw:
        raw = raw["fastq"]
    settings = parse_fastq_settings(raw, sequence_type)
    if settings is None:
        return default_fastq_settings()
    return settings


def _write_template(resource_name: str, output_file: Path) -> None:
    template_path = files("fastamodeller").joinpath("resources").joinpath(resource_name)
    try:
        output_file.write_bytes(template_path.read_bytes())
    except OSError as exc:
        raise click.ClickException(f"Could not write template: {exc}") from exc
    click.echo(f"Template written to {output_file}")


if __name__ == "__main__":
    cli()
