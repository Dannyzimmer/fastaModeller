"""Seeded random number generator helpers."""

from __future__ import annotations

import random
import secrets

from ..errors import ConfigError


def resolve_seed(explicit: int | None, configured: int | None) -> int:
    """Resolve the effective seed, generating a random one when needed.

    ``0`` is a valid seed and must not be treated as a false value.
    """
    if explicit is not None:
        if isinstance(explicit, bool) or not isinstance(explicit, int):
            raise ConfigError("The seed must be an integer")
        if explicit < 0:
            raise ConfigError("The seed must be greater than or equal to 0")
        return explicit
    if configured is not None:
        return configured
    return secrets.randbits(31)


def batch_rng(seed: int, base_id: str) -> random.Random:
    """Return an independent RNG for a batch.

    Deriving the RNG from the master seed and the batch identifier makes a
    batch reproducible even if other batches are added, removed or reordered.
    """
    return random.Random(f"{seed}:{base_id}")
