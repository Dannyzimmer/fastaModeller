"""Tandem repeat generation."""

from __future__ import annotations

import random

from ..config.models import Repeat
from .models import RepeatOccurrence


def generate_repeats(
    repeats: tuple[Repeat, ...], rng: random.Random
) -> tuple[RepeatOccurrence, ...]:
    occurrences: list[RepeatOccurrence] = []
    for index, repeat in enumerate(repeats):
        if repeat.likelihood <= 0:
            continue
        if repeat.likelihood < 1.0 and rng.random() >= repeat.likelihood:
            continue
        reps = rng.randint(repeat.pattern_min_reps, repeat.pattern_max_reps)
        if reps <= 0:
            continue
        occurrences.append(
            RepeatOccurrence(
                spec_index=index,
                pattern=repeat.pattern,
                reps=reps,
                sequence=repeat.pattern * reps,
            )
        )
    return tuple(occurrences)
