"""Sequence assembly helpers."""

from __future__ import annotations

import random


def insert_blocks(base: str, blocks: list[str], rng: random.Random) -> str:
    """Insert *blocks* at random positions of *base*.

    Positions are chosen in base coordinates and blocks are applied in a stable
    sorted order. This avoids the quadratic cost of repeated ``list.insert``
    calls on long sequences.
    """
    if not blocks:
        return base
    positioned = [(rng.randint(0, len(base)), block) for block in blocks]
    positioned.sort(key=lambda item: item[0])

    parts: list[str] = []
    previous = 0
    for position, block in positioned:
        parts.append(base[previous:position])
        parts.append(block)
        previous = position
    parts.append(base[previous:])
    return "".join(parts)
