"""Residue composition sampling."""

from __future__ import annotations

import random
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

from ..errors import ConfigError


@dataclass(frozen=True)
class Composition:
    """Normalized symbol weights used to sample residues.

    Weights are kept as positive relative values; ``random.choices`` normalizes
    them internally. The mapping is stored read-only.
    """

    weights: Mapping[str, float]

    def __post_init__(self) -> None:
        if not self.weights:
            raise ConfigError("Composition cannot be empty")
        normalized: dict[str, float] = {}
        for raw_symbol, raw_weight in self.weights.items():
            symbol = str(raw_symbol).strip().upper()
            if len(symbol) != 1:
                raise ConfigError(f"Invalid composition symbol: {raw_symbol!r}")
            try:
                weight = float(raw_weight)
            except (TypeError, ValueError) as exc:
                raise ConfigError(
                    f"Weight for symbol '{symbol}' must be a number, got {raw_weight!r}"
                ) from exc
            if weight <= 0:
                raise ConfigError(f"Weight for symbol '{symbol}' must be greater than 0")
            normalized[symbol] = normalized.get(symbol, 0.0) + weight

        object.__setattr__(self, "weights", MappingProxyType(normalized))

    @property
    def symbols(self) -> tuple[str, ...]:
        return tuple(self.weights)

    def sample(self, rng: random.Random, length: int) -> str:
        """Return a random string of *length* residues."""
        if length <= 0:
            return ""
        return "".join(
            rng.choices(self.symbols, weights=tuple(self.weights.values()), k=length)
        )

    def sample_one(self, rng: random.Random) -> str:
        return rng.choices(
            self.symbols, weights=tuple(self.weights.values()), k=1
        )[0]

    def alternatives(self, symbol: str) -> tuple[tuple[str, ...], tuple[float, ...]]:
        """Return symbols and weights excluding *symbol* (for substitutions)."""
        symbols = tuple(item for item in self.symbols if item != symbol)
        values = tuple(
            weight for item, weight in self.weights.items() if item != symbol
        )
        return symbols, values

    def to_dict(self) -> dict[str, float]:
        return dict(self.weights)
