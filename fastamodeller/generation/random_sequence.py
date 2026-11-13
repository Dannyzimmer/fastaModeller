"""Random residue sequence generation."""

from __future__ import annotations

import random

from ..config.composition import Composition


class RandomSequenceGenerator:
    """Generate random sequences from a composition."""

    def __init__(self, composition: Composition) -> None:
        self._composition = composition

    def generate(self, rng: random.Random, length: int) -> str:
        return self._composition.sample(rng, length)
