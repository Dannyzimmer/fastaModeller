"""Sequencing-error simulation driven by quality scores."""

from __future__ import annotations

import random
from dataclasses import dataclass

from ..config.composition import Composition
from ..errors import GenerationError


@dataclass(frozen=True)
class ErrorResult:
    sequence: str
    errors: int


def apply_quality_errors(
    sequence: str,
    quality_scores: list[int],
    composition: Composition,
    rng: random.Random,
) -> ErrorResult:
    if len(sequence) != len(quality_scores):
        raise GenerationError("Sequence and quality lengths do not match")

    residues = list(sequence)
    alternatives: dict[str, tuple[tuple[str, ...], tuple[float, ...]]] = {}
    errors = 0
    for index, quality in enumerate(quality_scores):
        probability = 10.0 ** (-quality / 10.0)
        if rng.random() >= probability:
            continue
        residue = residues[index]
        if residue not in alternatives:
            alternatives[residue] = composition.alternatives(residue)
        symbols, weights = alternatives[residue]
        if not symbols:
            raise GenerationError(
                "Cannot simulate errors because the composition has no alternative symbols"
            )
        residues[index] = rng.choices(symbols, weights=weights, k=1)[0]
        errors += 1
    return ErrorResult(sequence="".join(residues), errors=errors)
