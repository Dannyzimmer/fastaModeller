"""Sequence helpers specific to FASTQ generation."""

from __future__ import annotations

from ..config.alphabets import SequenceType
from ..errors import GenerationError

_DNA_COMPLEMENT = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
    "B": "V",
    "D": "H",
    "H": "D",
    "V": "B",
    "N": "N",
}

_RNA_COMPLEMENT = {
    "A": "U",
    "C": "G",
    "G": "C",
    "U": "A",
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
    "B": "V",
    "D": "H",
    "H": "D",
    "V": "B",
    "N": "N",
}


def reverse_complement(sequence: str, sequence_type: SequenceType) -> str:
    if not sequence_type.nucleic:
        raise GenerationError("Reverse complement is only defined for DNA or RNA")
    mapping = _DNA_COMPLEMENT if sequence_type.name == "dna" else _RNA_COMPLEMENT
    try:
        return "".join(mapping[residue] for residue in reversed(sequence))
    except KeyError as exc:
        raise GenerationError(
            f"Cannot reverse-complement residue '{exc.args[0]}'"
        ) from exc
