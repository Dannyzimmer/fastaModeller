"""Insert splitting, gap filling and mutation."""

from __future__ import annotations

import random
from dataclasses import dataclass

from ..config.composition import Composition
from ..config.models import Insert
from .mutation import UniformMutationModel


@dataclass(frozen=True)
class InsertResult:
    sequence: str
    gaps: int
    mutations: int


def split_insert(sequence: str, minimum: int, maximum: int, rng: random.Random) -> list[str]:
    """Split *sequence* into fragments using between *minimum* and *maximum* cuts."""
    if maximum <= 0 or len(sequence) < 2:
        return [sequence]
    n_splits = rng.randint(minimum, maximum)
    if n_splits <= 0:
        return [sequence]
    positions = sorted(rng.sample(range(1, len(sequence) - 1), n_splits))
    boundaries = [0, *positions, len(sequence)]
    return [
        sequence[start:end]
        for start, end in zip(boundaries, boundaries[1:], strict=False)
    ]


def _gap_length(ave_gap: float, sd_gap: float, rng: random.Random) -> int:
    if sd_gap == 0:
        length = int(round(ave_gap))
    else:
        length = int(round(rng.normalvariate(ave_gap, sd_gap)))
    return max(0, length)


def generate_insert(
    insert: Insert,
    composition: Composition,
    mutation_model: UniformMutationModel,
    rng: random.Random,
) -> InsertResult:
    """Generate one insert copy with its gaps and mutation report."""
    fragments = split_insert(insert.sequence, insert.min_split, insert.max_split, rng)
    gaps = len(fragments) - 1
    pieces: list[str] = []
    for index, fragment in enumerate(fragments):
        pieces.append(fragment)
        if index < gaps:
            length = _gap_length(insert.ave_gap, insert.sd_gap, rng)
            pieces.append(composition.sample(rng, length))
    sequence = "".join(pieces)
    mutation = mutation_model.mutate(sequence, insert.mutation_rate, rng)
    return InsertResult(sequence=mutation.sequence, gaps=gaps, mutations=mutation.mutations)
