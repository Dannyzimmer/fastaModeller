# fastaModeller

[![PyPI](https://img.shields.io/pypi/v/fastamodeller.svg)](https://pypi.org/project/fastamodeller/)
[![Python](https://img.shields.io/pypi/pyversions/fastamodeller.svg)](https://pypi.org/project/fastamodeller/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Generate random DNA, RNA or protein sequences in FASTA format and synthetic
FASTQ reads from JSON configurations.

`fastaModeller` is a command-line tool, but the same engine is available as a
small Python library.

## Features

- Random sequences with a **final length** between `min_len` and `max_len`
  (inserts and repeats are included in the final length).
- Configurable residue composition for DNA, RNA and protein alphabets.
- IUPAC ambiguity symbols (`N`, `R`, `Y`, ...) and protein `B`, `Z`, `X`, `J`.
- Tandem repeat motifs with per-sequence likelihood.
- Inserts that can be split into fragments, separated by random gaps and
  mutated.
- Reproducible generation from a seed. Each batch derives an independent RNG
  from the master seed, so adding or reordering batches does not alter others.
- Streaming FASTA output (sequences are not retained in memory) and an
  incremental report.
- Reports include composition, GC content for nucleic acids, ambiguous
  fraction, insert mutations/gaps and repeat counts.
- Synthetic alignments against a generated or existing genome/proteome, with
  configurable identity, gap rate, gap lengths and within-group variable
  positions.
- Per-group gapped FASTA output and tabular alignment reports with target and
  observed metrics.
- Single-end and paired-end FASTQ output with configurable quality profiles,
  sequencing cycles and 3-prime adapter read-through.
- GFF3 and GTF annotation output for alignment group loci, including a
  sample-independent `annotate` command.

## Installation

```bash
python -m pip install fastamodeller
```

Or install it as an isolated command-line application:

```bash
pipx install fastamodeller
```

Python 3.10 or newer is required.

## Command line

```bash
# Write FASTA to stdout; the seed notice goes to stderr.
fastamodeller generate config.json

# Write files explicitly.
fastamodeller generate config.json -o output.fasta -r report.txt

# Only print the report.
fastamodeller generate config.json --only-report

# Override the seed (0 is a valid seed).
fastamodeller generate config.json --seed 0

# Read the configuration from stdin.
fastamodeller generate - -o output.fasta -r report.txt -q < config.json

# Validate without generating.
fastamodeller validate config.json

# Emit machine-readable progress lines on stderr for GUI integrations.
fastamodeller generate config.json --progress -q
# PHASE<TAB>generating_sequences
# PROGRESS<TAB>1<TAB>10
# PROGRESS<TAB>2<TAB>10
# ...

# Create a template.
fastamodeller template ./examples
```

## Catalog

`catalog` lists the contig names and lengths of an existing genome or proteome
FASTA without loading the sequences into memory.

```bash
# TSV: name<TAB>length
fastamodeller catalog genome.fa

# JSON with count, total_length and contigs
fastamodeller catalog genome.fa --json
```

Example JSON:

```json
{
  "count": 2,
  "total_length": 491149951,
  "contigs": [
    {"name": "chr1", "length": 248956422},
    {"name": "chr2", "length": 242193529}
  ]
}
```

The JSON keeps the original FASTA order. Contigs with no sequence are listed
with length `0`; the alignment workflow still rejects them.

## Synthetic alignments

The `alignments` command generates query sequences that are homologous to one
or more loci of a genome or proteome.

```bash
# Generate a genome and the query sequences.
fastamodeller alignments alignment_config.json \
  --genome-out genome.fa \
  --sequences-out queries.fa

# Also write one gapped alignment per group and a tabular report.
fastamodeller alignments alignment_config.json \
  --genome-out genome.fa \
  --sequences-out queries.fa \
  --aligned-dir aligned/ \
  --report report.txt

# Use an existing genome/proteome.
fastamodeller alignments alignment_config.json \
  --genome-input genome.fa \
  --sequences-out queries.fa

# Emit progress phases and sequence counters for GUI integrations.
fastamodeller alignments alignment_config.json \
  --genome-out genome.fa \
  --sequences-out queries.fa \
  --progress -q

# Omit the reference row from aligned FASTA files.
fastamodeller alignments alignment_config.json \
  --genome-input genome.fa \
  --sequences-out queries.fa \
  --aligned-dir aligned/ \
  --no-reference

# Validate an alignment configuration.
fastamodeller validate-alignments alignment_config.json

# Create an alignment configuration template.
fastamodeller template-alignments ./examples
```

Alignment configuration example:

```json
{
    "molecule": "dna",
    "seed": 42,
    "id_padding": 4,
    "seq_wrap": 70,
    "genome": {
        "source": "generate",
        "sequences": [
            {
                "base_id": "chr1",
                "generate": 1,
                "min_len": 100000,
                "max_len": 100000,
                "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25}
            }
        ]
    },
    "groups": [
        {
            "id": "G1",
            "count": 5,
            "region_len": {"min": 1000, "max": 2000},
            "identity": 0.95,
            "gap_rate": 0.02,
            "indel_deletion_fraction": 0.5,
            "gap_length": {"min": 1, "max": 10, "mean": 3},
            "variable_positions": 0.01,
            "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25}
        }
    ]
}
```

For an existing genome/proteome, replace `genome` with:

```json
"genome": {"source": "fasta", "path": "genome.fa"}
```

Each group uses one shared reference locus. If `locus` is provided, its
coordinates take priority over `region_len`:

```json
"locus": {"contig": "chr1", "start": 1001, "end": 2000}
```

The generated query FASTA contains ungapped sequences. Headers include
NCBI-style metadata:

```text
>G1_0001 [group=G1] [locus=chr1:1001-2000] [sequence=1] [identity_target=0.9500] [identity_observed=0.9520] [gap_rate_target=0.0200] [gap_rate_observed=0.0198] [variable_positions=0.0100] [length=1240]
```

- `identity` is the expected fraction of non-gap reference positions that
  match the reference.
- `variable_positions` is the fraction of reference columns that are
  polymorphic within the group; gaps are excluded.
- `gap_rate` is the expected fraction of alignment columns occupied by gaps.
- `indel_deletion_fraction` splits gaps between deletions and insertions
  (`0.5` means 50/50).
- `gap_length` controls the minimum, maximum and average length of each gap.
- The genome is never loaded completely into memory: the FASTA is cataloged in
  a first pass and regions are extracted in a second streaming pass.

### Aligned FASTA output

`--aligned-dir DIR` writes one file per group:

```text
aligned/
  001_G1.aligned.fa
  002_G2.aligned.fa
```

Each file is an independent multiple alignment. Rows have the same length
within a group. By default the reference segment is included as the first row;
use `--no-reference` to omit it. Insertions are represented as extra columns,
where the owner sequence has bases and all other rows, including the
reference, have `-`. Deletions are represented as `-` in the affected query
rows.

### Alignment report

`--report PATH` writes a tabular text report with one summary row per group and
one row per generated sequence. It includes target and observed identity, gap
rate, variable positions, gap counts, deletion/insertion bases and gap-length
statistics. Use `--report -` to write it to stdout.

`python -m fastamodeller` is equivalent to the `fastamodeller` command.
The alias `fastaModeller` is also installed for backwards compatibility.

Use `-q/--quiet` to suppress the seed notice. The seed is always included in
the report.

The `--progress` option writes `PHASE` and `PROGRESS` lines to `stderr`; it
does not change FASTA or report output.

## Configuration format

```json
{
    "molecule": "dna",
    "id_padding": 4,
    "seq_wrap": 70,
    "seed": false,
    "sequences": [
        {
            "base_id": "TEST",
            "generate": 10,
            "min_len": 500,
            "max_len": 1000,
            "proportion": {"A": 0.20, "T": 0.25, "C": 0.20, "G": 0.35},
            "repeats": [
                {
                    "likelihood": 0.5,
                    "pattern": "ATCATT",
                    "pattern_min_reps": 10,
                    "pattern_max_reps": 50
                }
            ],
            "inserts": [
                {
                    "total": 4,
                    "min_split": 0,
                    "max_split": 5,
                    "ave_gap": 5,
                    "sd_gap": 2,
                    "mutation_rate": 0.05,
                    "sequence": "CCCCCCTTAAACACTTATACGGTAG"
                }
            ]
        }
    ]
}
```

### Top-level fields

| Field | Meaning |
|---|---|
| `molecule` | `dna` (default), `rna` or `protein`. One molecule per file. |
| `id_padding` | Width of the numeric suffix in FASTA identifiers. |
| `seq_wrap` | Line width. `false` or `0` disables wrapping. |
| `seed` | Optional integer for reproducibility. Omit or use `false` for a random seed. |
| `sequences` | List of sequence groups (batches). Required and non-empty. |

### Sequence fields

- `base_id`: unique prefix for FASTA identifiers (`TEST0001`, ...).
- `generate`: number of sequences in the batch.
- `min_len` / `max_len`: bounds for the **final** sequence length. If the
  inserts and repeats of a given sequence exceed `max_len`, generation raises a
  clear error rather than silently exceeding the limit.
- `proportion`: relative weight per residue. If omitted, a uniform composition
  over the canonical alphabet is used.
- `repeats`: for each sequence, the repeat is included with probability
  `likelihood`; its tandem copy count is sampled between
  `pattern_min_reps` and `pattern_max_reps`.
- `inserts`: `total` copies are distributed across the batch, so every
  requested copy is used. Each copy may be split into fragments
  (`min_split`/`max_split`), separated by normally distributed gaps
  (`ave_gap`/`sd_gap`) and mutated per residue (`mutation_rate`).

### Alphabets

- DNA: `A C G T`, plus IUPAC ambiguity `R Y S W K M B D H V N`.
- RNA: `A C G U`, plus the same ambiguity codes.
- Protein: the 20 standard amino acids, plus `B Z X J U O`.

Ambiguity symbols are accepted in inserts, repeats and compositions. To emit
them in the random filler, include them in `proportion`.

## Python API

```python
from fastamodeller import ConfigLoader, generate_to_files

config = ConfigLoader("config.json").load()
result = generate_to_files(
    config,
    fasta_path="output.fasta",
    report_path="report.txt",
)
print(result.seed)
```

The CLI is the recommended integration path for other applications.

## Integration with SeqModeller

SeqModeller can invoke the CLI without depending on the old `libs/` package:

```python
import json
import subprocess
import sys

result = subprocess.run(
    [
        sys.executable,
        "-m",
        "fastamodeller",
        "generate",
        "-",
        "-o",
        str(fasta_path),
        "-r",
        str(report_path),
        "-q",
    ],
    input=json.dumps(config),
    text=True,
    capture_output=True,
)

if result.returncode != 0:
    raise RuntimeError(result.stderr.strip())
```

Exit codes: `0` success, `1` configuration or generation error, `2` command
usage error. Errors are written to stderr. FASTA, report and configuration
files are written atomically.

## FASTQ output

FASTQ can be produced alongside FASTA or from an existing FASTA file.

```bash
# Single-end FASTQ from generated sequences
fastamodeller generate config.json --fastq-out reads.fastq.gz

# Paired-end FASTQ
fastamodeller generate config.json \
  --fastq-out reads_R1.fastq.gz \
  --fastq-r2-out reads_R2.fastq.gz

# FASTQ from alignment queries
fastamodeller alignments config.json \
  --genome-out genome.fa \
  --sequences-out queries.fa \
  --fastq-out queries.fastq.gz

# Convert an existing FASTA
fastamodeller fastq input.fa -o reads.fastq.gz --fastq-config fastq.json
```

Configure FASTQ generation with a `fastq` block:

```json
{
  "fastq": {
    "quality": {"mode": "constant", "value": 30},
    "cycles": null,
    "paired_end": false,
    "pairs_per_sequence": 1,
    "adapter_3prime": null,
    "simulate_errors": false,
    "encoding": "phred+33"
  }
}
```

- `cycles: null` writes one read per generated sequence.
- A positive `cycles` splits single-end sequences into reads of that size;
  `read_length` remains accepted as a compatibility alias.
- For paired-end, `cycles` is required; `insert_size` supports `min`, `max`
  and `mean`, and `pairs_per_sequence` controls how many pairs are emitted per
  source sequence.
- `R2` is the reverse complement of the fragment end.
- `adapter_3prime` enables Illumina-style read-through: short inserts are
  completed with the adapter up to `cycles`; R2 uses the reverse-complement of
  the adapter.
- Quality modes: `constant`, `profile`, `uniform` and `normal`.
- `simulate_errors: true` applies quality-driven errors only to the biological
  insert. The adapter remains intact. A warning is printed; FASTA, genome and
  aligned outputs remain error-free.
- `.fastq.gz` outputs are gzip-compressed and written atomically.

The standalone `fastq` command supports `--molecule dna|rna`, `--r2-out` and
`--fastq-config`.

## GFF3 and GTF annotations

`alignments` can write annotations for the reference loci used by each
alignment group:

```bash
fastamodeller alignments config.json \
  --genome-out genome.fa \
  --sequences-out queries.fa \
  --gff-out annotations.gff3 \
  --gtf-out annotations.gtf
```

Each alignment group is represented as one gene model:

- `gene`
- `mRNA` (GFF3) or `transcript` (GTF)
- `exon`

Features use the reference locus coordinates from the alignment configuration,
`source=fastaModeller`, strand `+`, and target metrics in the attributes.
GFF3 includes `##sequence-region` entries for every contig in the genome.
GTF uses `gene_id`, `transcript_id` and `exon_number` attributes.

Annotations work with generated genomes and with `--genome-input`. The
`generate` command does not write annotations; it has no alignment groups.

### Reference-only annotations

`annotate` writes annotations for every configured group without generating
queries, FASTA sequences or FASTQ:

```bash
fastamodeller annotate config.json \
  --genome-input genome.fa \
  --gff-out reference.gff3 \
  --gtf-out reference.gtf
```

If the configuration contains a FASTA genome, `--genome-input` can be omitted:

```json
"genome": {"source": "fasta", "path": "genome.fa"}
```

The reference annotation contains gene/transcript/exon features with only
`group` and `locus` attributes. It does not include sample counts or simulation
metrics. Random loci use the same seed logic as `alignments`; use `--seed` to
reproduce them across runs.

## Architecture

```text
fastamodeller/
  config/      # immutable models, alphabets, composition, loader, validation
  generation/  # RNG, mutation, repeats, inserts, assembly, service
  alignment/   # FASTA catalog/streaming, loci, gaps, variation, rows, report
  fastq/       # quality models, error simulation and FASTQ writers
  annotation/  # GFF3/GTF models, builders and writers
  reporting/   # incremental statistics and text formatting
  output/      # atomic FASTA/report/config writers
  cli.py       # Click commands
```

Generation depends on small protocols (composition sampling, mutation,
sequence types) and receives them from the configuration. Adding a new molecule
is a matter of registering a `SequenceType` and its composition; the generation
and reporting code contains no DNA-specific conditions.

## Development

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m ruff check fastamodeller tests fastaModeller.py deploy.py
python -m mypy fastamodeller/config fastamodeller/generation fastamodeller/alignment fastamodeller/reporting fastamodeller/output fastamodeller/cli.py
```

To build, inspect and publish a release:

```bash
python -m build
python -m twine check dist/*
python -m twine upload dist/*
```

## License

MIT. See [LICENSE](LICENSE).
