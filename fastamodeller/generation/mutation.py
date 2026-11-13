"""Residue substitution models."""

from __future__ import annotations

import random
from dataclasses import dataclass

from ..config.composition import Composition
from ..errors import GenerationError


@dataclass(frozen=True)
class MutationResult:
    sequence: str
    mutations: int


class UniformMutationModel:
    """Substitute each residue uniformly using the configured composition.

    The current residue is excluded from the alternatives, so every counted
    mutation is an actual change.
    """

    def __init__(self, composition: Composition) -> None:
        self._composition = composition

    def mutate(self, sequence: str, rate: float, rng: random.Random) -> MutationResult:
        if rate <= 0 or not sequence:
            return MutationResult(sequence=sequence, mutations=0)

        alternatives: dict[str, tuple[tuple[str, ...], tuple[float, ...]]] = {}
        residues = list(sequence)
        mutations = 0
        for index, residue in enumerate(residues):
            if rng.random() >= rate:
                continue
            if residue not in alternatives:
                alternatives[residue] = self._composition.alternatives(residue)
            symbols, weights = alternatives[residue]
            if not symbols:
                raise GenerationError(
                    "Cannot mutate a sequence when the composition has no alternative symbols"
                )
            replacement = rng.choices(symbols, weights=weights, k=1)[0]
            residues[index] = replacement
            mutations += 1
        return MutationResult(sequence="".join(residues), mutations=mutations)
