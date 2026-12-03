"""Reusable configuration parsing helpers."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from ..errors import ConfigError
from .alphabets import SequenceType
from .composition import Composition


def as_int(value: Any, field: str, *, minimum: int | None = None) -> int:
    if isinstance(value, bool):
        raise ConfigError(f"'{field}' must be an integer, got a boolean")
    if isinstance(value, int):
        result = value
    elif isinstance(value, float) and value.is_integer():
        result = int(value)
    else:
        raise ConfigError(f"'{field}' must be an integer, got {value!r}")
    if minimum is not None and result < minimum:
        raise ConfigError(f"'{field}' must be greater than or equal to {minimum}")
    return result


def as_float(value: Any, field: str, *, minimum: float | None = None) -> float:
    if isinstance(value, bool):
        raise ConfigError(f"'{field}' must be a number, got a boolean")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"'{field}' must be a number, got {value!r}") from exc
    if minimum is not None and result < minimum:
        raise ConfigError(f"'{field}' must be greater than or equal to {minimum}")
    return result


def as_fraction(value: Any, field: str) -> float:
    result = as_float(value, field, minimum=0.0)
    if result > 1.0:
        raise ConfigError(f"'{field}' must be between 0 and 1")
    return result


def as_mapping(value: Any, field: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise ConfigError(f"'{field}' must be an object, got {type(value).__name__}")
    return value


def as_sequence(value: Any, field: str) -> Sequence[Any]:
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
        raise ConfigError(f"'{field}' must be an array, got {type(value).__name__}")
    return value


def require(mapping: Mapping[str, Any], key: str, context: str) -> Any:
    if key not in mapping:
        raise ConfigError(f"Missing required key '{key}' in {context}")
    return mapping[key]


def parse_composition(
    raw: Any, sequence_type: SequenceType, context: str
) -> Composition:
    if raw is None:
        return Composition(sequence_type.default_weights())
    mapping = as_mapping(raw, f"{context}.proportion")
    composition = Composition(mapping)
    invalid = sorted(
        symbol for symbol in composition.symbols if symbol not in sequence_type.allowed
    )
    if invalid:
        raise ConfigError(
            f"{context}.proportion contains symbols outside the "
            f"{sequence_type.name} alphabet: {', '.join(invalid)}"
        )
    return composition


def parse_seed(raw: Any) -> int | None:
    if raw is None or raw is False:
        return None
    if raw is True:
        raise ConfigError("The seed must be an integer, not a boolean")
    if isinstance(raw, int):
        seed = raw
    elif isinstance(raw, str):
        text = raw.strip()
        if not text:
            return None
        try:
            seed = int(text)
        except ValueError as exc:
            raise ConfigError(f"The seed must be an integer, got {raw!r}") from exc
    else:
        raise ConfigError(f"The seed must be an integer, got {raw!r}")
    if seed < 0:
        raise ConfigError("The seed must be greater than or equal to 0")
    return seed


def parse_seq_wrap(raw: Any) -> int | None:
    if raw is None or raw is False or raw == 0:
        return None
    if raw is True:
        raise ConfigError("'seq_wrap' must be a positive integer or false")
    return as_int(raw, "seq_wrap", minimum=1)
