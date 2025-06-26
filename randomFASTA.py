#!/usr/bin/env python3
from libs.Generator.generator import Generator
import click
import os
import shutil

@click.group()
def cli():
    """
    A random FASTA generator from JSON config files.
    """
    pass

@cli.command('generate')
@click.argument('config_path', type=click.Path(exists=True), required=True)
@click.option('-r', '--report', is_flag=True, default=False, help="Adds a report as a header of the FASTA.")
@click.option('-R', '--only-report', is_flag=True, default=False, help="Print only the report of the generation.")
@click.option('-s', '--seed', default=None, help="Set a custom seed for the generation.")
def _config_generate(config_path, report, only_report, seed):
    gen = Generator(config_path, seed = seed)
    rep, fasta = gen.get_generated_fasta()
    if report or only_report:
        for line in rep:
            click.echo(line)
        click.echo("")
    if not only_report:
        for seq in fasta:
            click.echo(seq)

@cli.command('template')
@click.argument('directory', type=click.Path(exists=True, file_okay=False), required=True)
def _config_generate(directory):
    """Creates a JSON config template `fasta_config.json` on the given directory."""
    template_path = os.path.join(os.path.dirname(__file__), "config_template.json")
    output_file = os.path.join(directory, 'fasta_config.json')
    shutil.copyfile(template_path, output_file)

if __name__ == '__main__':
    cli()
