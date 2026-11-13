# fastaModeller

Generate random DNA, RNA or protein sequences in FASTA format from a JSON
configuration file. The project ships both a command-line interface and an
optional PyQt6 desktop application.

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

## Installation

```bash
python -m pip install -e .
# Desktop application:
python -m pip install -e ".[gui]"
```

Python 3.10 or newer is required.

## Command line

```bash
# Write FASTA to stdout; the seed notice goes to stderr.
fastaModeller generate config.json

# Write files explicitly.
fastaModeller generate config.json -o output.fasta -r report.txt

# Only print the report.
fastaModeller generate config.json --only-report

# Override the seed (0 is a valid seed).
fastaModeller generate config.json --seed 0

# Validate without generating.
fastaModeller validate config.json

# Create a template.
fastaModeller template ./examples
```

Use `-q/--quiet` to suppress the seed notice.

## Desktop application

```bash
python App.py
```

The GUI supports the same configuration features, a dynamic composition editor
for the selected molecule, background generation with progress and a recent
files list stored in the user's application-config directory.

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

## Architecture

```text
fastamodeller/
  config/      # immutable models, alphabets, composition, loader, validation
  generation/  # RNG, mutation, repeats, inserts, assembly, service
  reporting/   # incremental statistics and text formatting
  output/      # atomic FASTA/report/config writers
  gui/         # PyQt6 interface
  cli.py       # Click commands
```

Generation depends on small protocols (composition sampling, mutation,
sequence types) and receives them from the configuration. Adding a new molecule
is a matter of registering a `SequenceType` and its composition; the generation
and reporting code contains no DNA-specific conditions.

## Development

```bash
python -m pytest
python -m ruff check fastamodeller tests
```

`deploy.py` builds a standalone binary with Nuitka inside Singularity:

```bash
./deploy.py --config deploy-config.json --dry-run
./deploy.py --config deploy-config.json --verbose
```
