#!/usr/bin/env python3
from libs.Generator.generator import Generator
import click
import os
import shutil

VERSION = "0.1.0"

class IncompatibleFlags(click.ClickException):
    def __init__(self, message):
        super().__init__(message)

@click.group()
def cli():
    """
    A random FASTA generator from JSON config files.
    """
    pass

@click.version_option(version=VERSION, message="fastaModeler v%(version)s")

@cli.command('generate')
@click.argument('config_path', type=click.Path(exists=True), required=True)
@click.option('-r', '--report', type=click.Path(exists=False, file_okay=True, dir_okay=False), help="Writes a report of the generation on the given file.")
@click.option('-R', '--only-report', is_flag=True, default=False, help="Print only the report to the stdout.")
@click.option('-s', '--seed', default=None, help="Set a custom seed for the generation.")
def _config_generate(config_path, report, only_report, seed):
    """Generate a FASTA from a config file."""
    gen = Generator(config_path, seed = seed)
    rep, fasta = gen.get_generated_fasta()

    if report and only_report:
        raise IncompatibleFlags("Flags `--report` and `--only-report` can not be used together.")

    if report:
        with open(report, mode='w') as f:
            for line in rep:
                f.write(f'{line}\n') 
    if only_report:
        for line in rep:
            click.echo(line)
        click.echo("")
    if not only_report:
        for seq in fasta:
            click.echo(seq)

@cli.command('template')
@click.argument('directory', type=click.Path(exists=True, file_okay=False), required=True)
def _config_generate(directory):
    """Creates a config template in JSON on the given directory."""
    template_path = os.path.join(os.path.dirname(__file__), "config_template.json")
    output_file = os.path.join(directory, 'fasta_config.json')
    shutil.copyfile(template_path, output_file)

if __name__ == '__main__':
    cli()
