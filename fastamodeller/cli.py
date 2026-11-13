"""Command-line interface."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import click

from . import __version__
from .config.loader import ConfigLoader
from .errors import ConfigError, FastaModellerError
from .generation.service import generate_to_files
from .reporting.formatter import format_report


@click.group()
@click.version_option(version=__version__, message="fastaModeller v%(version)s")
def cli() -> None:
    """Generate random FASTA sequences from JSON configuration files."""


@cli.command("generate")
@click.argument("config_path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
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
def generate(
    config_path: Path,
    output: Path | None,
    report: Path | None,
    only_report: bool,
    seed: int | None,
    quiet: bool,
) -> None:
    """Generate a FASTA file from CONFIG_PATH."""
    if report is not None and only_report:
        raise click.UsageError("--report and --only-report cannot be used together")

    try:
        config = ConfigLoader(config_path).load()
        if only_report:
            result = generate_to_files(config, seed=seed)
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
        )
        if result is not None and not quiet:
            click.echo(f"Seed: {result.seed}", err=True)
    except (ConfigError, FastaModellerError) as exc:
        raise click.ClickException(str(exc)) from exc


@cli.command("validate")
@click.argument("config_path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def validate(config_path: Path) -> None:
    """Validate CONFIG_PATH without generating sequences."""
    try:
        config = ConfigLoader(config_path).load()
    except ConfigError as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(
        f"Configuration is valid: molecule={config.molecule}, "
        f"batches={len(config.sequences)}, sequences={config.total_sequences}"
    )


@cli.command("template")
@click.argument("directory", type=click.Path(exists=True, file_okay=False, path_type=Path))
def template(directory: Path) -> None:
    """Create a configuration template in DIRECTORY."""
    template_path = Path(__file__).parent / "resources" / "config_template.json"
    output_file = directory / "fasta_config.json"
    shutil.copyfile(template_path, output_file)
    click.echo(f"Template written to {output_file}")


if __name__ == "__main__":
    cli()
