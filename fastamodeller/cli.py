"""Command-line interface."""

from __future__ import annotations

import json
import sys
from importlib.resources import files
from pathlib import Path
from typing import TextIO

import click

from . import __version__
from .alignment.fasta_catalog import FastaCatalog
from .alignment.loader import AlignmentConfigLoader
from .alignment.service import generate_alignments
from .config.loader import ConfigLoader
from .errors import FastaModellerError
from .generation.service import generate_to_files
from .reporting.formatter import format_report


@click.group()
@click.version_option(version=__version__, message="fastaModeller v%(version)s")
def cli() -> None:
    """Generate random FASTA sequences from JSON configuration files."""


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
@click.option("-s", "--seed", type=int, default=None, help="Override the configuration seed.")
@click.option("-q", "--quiet", is_flag=True, default=False, help="Do not print the seed notice.")
@click.option("--progress", is_flag=True, default=False, help="Emit progress lines to stderr.")
def generate(
    config_path: TextIO,
    output: Path | None,
    report: Path | None,
    only_report: bool,
    seed: int | None,
    quiet: bool,
    progress: bool,
) -> None:
    """Generate a FASTA file from CONFIG_PATH (use '-' for stdin)."""
    if report is not None and only_report:
        raise click.UsageError("--report and --only-report cannot be used together")

    try:
        config = ConfigLoader(config_path).load()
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
    seed: int | None,
    quiet: bool,
    progress: bool,
) -> None:
    """Generate synthetic sequences against a genome/proteome."""
    try:
        config = AlignmentConfigLoader(config_path).load()
        report_target = sys.stdout if report is not None and str(report) == "-" else report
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


def _write_template(resource_name: str, output_file: Path) -> None:
    template_path = files("fastamodeller").joinpath("resources").joinpath(resource_name)
    try:
        output_file.write_bytes(template_path.read_bytes())
    except OSError as exc:
        raise click.ClickException(f"Could not write template: {exc}") from exc
    click.echo(f"Template written to {output_file}")


if __name__ == "__main__":
    cli()
