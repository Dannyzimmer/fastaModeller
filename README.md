# fastaModeller
Modeling and generation of FASTA files from configuration files in JSON.

## Overview
fastaModeller is a command-line utility that generates one or more random nucleotide
sequences in FASTA format, according to specifications given in a JSON configuration 
file. Its main features are:

- Generating sequences with random lengths within given bounds.

- Controlling overall nucleotide composition (proportions of A, T, C, G).

- Inserting repeat motifs with given likelihoods and repeat counts.

- Inserting specific sequences ("inserts") a configurable number of times, 
possibly splitting them, spacing them according to a gap distribution, and 
applying mutation rates.

- Wrapping sequence lines at a specified column width.

- Producing a single FASTA file containing all generated sequences.

- Using custom seeds to replicate the generation of FASTA files from the same configuration file.

- Producing a detailed report with the properties of the generated FASTA.

## Features

- **ID Padding**: Numeric suffixes appended to a base identifier are zero-padded to a fixed width (e.g., width=4 yields `TEST0001`, `TEST0002`, …).
- **Line Wrapping**: Sequences are wrapped at a configurable column width (e.g., 70 bases per line). If set to `false`, sequences are not wrapped.
- **Seed**: Optional integer to initialize the pseudo-random generator for reproducibility; omit or set to `false` to use a new random seed each run.
- **Length Range**: For each group, sequences are generated with random lengths between `min_len` and `max_len`.
- **Nucleotide Composition**: Base frequencies (A/T/C/G) are sampled in approximate proportions specified in the config.
- **Repeats**:
  - For each repeat specification, there is a `likelihood` (probability that this repeat motif is included at all in a given sequence).
  - If included, a random number of tandem copies (`pattern_min_reps` to `pattern_max_reps`) of the motif are inserted at random position(s) in the sequence.
- **Inserts**:
  - Each insert entry has a `total` count indicating how many times to insert that sequence across generated sequences.
  - `max_split` / `min_split`: If >0, the insert sequence may be split into fragments; the number of splits is randomly chosen between these bounds. If both zero, the insert is used as a single contiguous block.
  - `ave_gap` / `sd_gap`: When splitting an insert into fragments, these parameters govern the average and standard deviation of lengths of gaps (random sequence between fragments) in the split insert before reinsertion.
  - `mutation_rate`: Each sequence nucleotide may be mutated at this probability when inserted, to introduce variation.
- **Batch Generation**: Can handle multiple “sequence groups” (each with its own `base_id`, `generate`, length and composition settings, repeats, and inserts) in one run.

## Configuration File Format

The configuration is a JSON file with the following format:
```json
{
    "id_padding": 4,
    "seq_wrap": 70,
    "seed": false,
    "sequences": [
        {   
            "base_id": "",
            "generate": 1,
            "max_len": 0,
            "min_len": 0,
            "proportion": {"A": 0.25, "T": 0.25, "C": 0.25, "G": 0.25},
            "repeats": [
                {
                    "likelihood": 0,
                    "pattern": "",
                    "pattern_max_reps": 0,
                    "pattern_min_reps": 0 
                }
            ],
            "inserts": [
                {
                    "total": 0,
                    "max_split": 0,
                    "min_split": 0,
                    "ave_gap": 0,
                    "sd_gap": 0,
                    "mutation_rate": 0.0,
                    "sequence": ""
                }
            ]
            
        }
    ]

}
```