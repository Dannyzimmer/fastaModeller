"""Configuration parsing and validation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from ..errors import ConfigError
from .alphabets import SequenceType, get_sequence_type
from .composition import Composition
from .models import Config, Insert, Repeat, SequenceSpec


def _as_int(value: Any, field: str, *, minimum: int | None = None) -> int:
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


def _as_float(value: Any, field: str, *, minimum: float | None = None) -> float:
    if isinstance(value, bool):
        raise ConfigError(f"'{field}' must be a number, got a boolean")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"'{field}' must be a number, got {value!r}") from exc
    if minimum is not None and result < minimum:
        raise ConfigError(f"'{field}' must be greater than or equal to {minimum}")
    return result


def _as_mapping(value: Any, field: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise ConfigError(f"'{field}' must be an object, got {type(value).__name__}")
    return value


def _as_sequence(value: Any, field: str) -> Sequence[Any]:
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
        raise ConfigError(f"'{field}' must be an array, got {type(value).__name__}")
    return value


def _require(mapping: Mapping[str, Any], key: str, context: str) -> Any:
    if key not in mapping:
        raise ConfigError(f"Missing required key '{key}' in {context}")
    return mapping[key]


def _parse_composition(raw: Any, sequence_type: SequenceType, context: str) -> Composition:
    if raw is None:
        return Composition(sequence_type.default_weights())
    mapping = _as_mapping(raw, f"{context}.proportion")
    composition = Composition(mapping)
    invalid = sorted(symbol for symbol in composition.symbols if symbol not in sequence_type.allowed)
    if invalid:
        raise ConfigError(
            f"{context}.proportion contains symbols outside the "
            f"{sequence_type.name} alphabet: {', '.join(invalid)}"
        )
    return composition


def _parse_repeat(raw: Any, sequence_type: SequenceType, context: str) -> Repeat:
    mapping = _as_mapping(raw, context)
    pattern = sequence_type.normalize(mapping.get("pattern", ""))
    likelihood = _as_float(mapping.get("likelihood", 0.0), f"{context}.likelihood", minimum=0.0)
    if likelihood > 1.0:
        raise ConfigError(f"'{context}.likelihood' must be between 0 and 1")
    minimum = _as_int(mapping.get("pattern_min_reps", 0), f"{context}.pattern_min_reps", minimum=0)
    maximum = _as_int(mapping.get("pattern_max_reps", 0), f"{context}.pattern_max_reps", minimum=0)
    if minimum > maximum:
        raise ConfigError(f"'{context}.pattern_min_reps' cannot be greater than pattern_max_reps")
    if likelihood > 0 and not pattern:
        raise ConfigError(f"'{context}.pattern' cannot be empty when likelihood is greater than 0")
    if pattern:
        sequence_type.validate(pattern, context=f"{context}.pattern")
    return Repeat(
        likelihood=likelihood,
        pattern=pattern,
        pattern_min_reps=minimum,
        pattern_max_reps=maximum,
    )


def _parse_insert(
    raw: Any, sequence_type: SequenceType, composition: Composition, context: str
) -> Insert:
    mapping = _as_mapping(raw, context)
    total = _as_int(mapping.get("total", 0), f"{context}.total", minimum=0)
    minimum = _as_int(mapping.get("min_split", 0), f"{context}.min_split", minimum=0)
    maximum = _as_int(mapping.get("max_split", 0), f"{context}.max_split", minimum=0)
    if minimum > maximum:
        raise ConfigError(f"'{context}.min_split' cannot be greater than max_split")
    ave_gap = _as_float(mapping.get("ave_gap", 0.0), f"{context}.ave_gap", minimum=0.0)
    sd_gap = _as_float(mapping.get("sd_gap", 0.0), f"{context}.sd_gap", minimum=0.0)
    mutation_rate = _as_float(
        mapping.get("mutation_rate", 0.0), f"{context}.mutation_rate", minimum=0.0
    )
    if mutation_rate >= 1.0:
        raise ConfigError(f"'{context}.mutation_rate' must be lower than 1")
    sequence = sequence_type.normalize(mapping.get("sequence", ""))
    if total > 0 and not sequence:
        raise ConfigError(f"'{context}.sequence' cannot be empty when total is greater than 0")
    if sequence:
        sequence_type.validate(sequence, context=f"{context}.sequence")
    max_allowed_split = max(0, len(sequence) - 2)
    if maximum > max_allowed_split:
        raise ConfigError(
            f"'{context}.max_split' cannot exceed {max_allowed_split} "
            f"for an insert of length {len(sequence)}"
        )
    if mutation_rate > 0 and len(composition.symbols) < 2:
        raise ConfigError(
            f"'{context}.mutation_rate' requires a composition with at least two symbols"
        )
    return Insert(
        total=total,
        min_split=minimum,
        max_split=maximum,
        ave_gap=ave_gap,
        sd_gap=sd_gap,
        mutation_rate=mutation_rate,
        sequence=sequence,
    )


def _parse_sequence_spec(raw: Any, sequence_type: SequenceType, index: int) -> SequenceSpec:
    context = f"sequences[{index}]"
    mapping = _as_mapping(raw, context)
    base_id = str(_require(mapping, "base_id", context)).strip()
    if not base_id:
        raise ConfigError(f"'{context}.base_id' cannot be empty")
    generate = _as_int(_require(mapping, "generate", context), f"{context}.generate", minimum=0)
    minimum_len = _as_int(_require(mapping, "min_len", context), f"{context}.min_len", minimum=0)
    maximum_len = _as_int(_require(mapping, "max_len", context), f"{context}.max_len", minimum=0)
    if minimum_len > maximum_len:
        raise ConfigError(f"'{context}.min_len' cannot be greater than max_len")
    composition = _parse_composition(mapping.get("proportion"), sequence_type, context)

    repeats_raw = mapping.get("repeats", [])
    if repeats_raw is None:
        repeats_raw = []
    repeats = tuple(
        _parse_repeat(item, sequence_type, f"{context}.repeats[{position}]")
        for position, item in enumerate(_as_sequence(repeats_raw, f"{context}.repeats"))
    )

    inserts_raw = mapping.get("inserts", [])
    if inserts_raw is None:
        inserts_raw = []
    inserts = tuple(
        _parse_insert(
            item,
            sequence_type,
            composition,
            f"{context}.inserts[{position}]",
        )
        for position, item in enumerate(_as_sequence(inserts_raw, f"{context}.inserts"))
    )

    return SequenceSpec(
        base_id=base_id,
        generate=generate,
        min_len=minimum_len,
        max_len=maximum_len,
        proportion=composition,
        repeats=repeats,
        inserts=inserts,
    )


def _parse_seed(raw: Any) -> int | None:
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


def _parse_seq_wrap(raw: Any) -> int | None:
    if raw is None or raw is False or raw == 0:
        return None
    if raw is True:
        raise ConfigError("'seq_wrap' must be a positive integer or false")
    width = _as_int(raw, "seq_wrap", minimum=1)
    return width


def parse_config(raw: Any) -> Config:
    """Validate *raw* and return an immutable :class:`Config`."""
    mapping = _as_mapping(raw, "configuration")
    sequence_type = get_sequence_type(mapping.get("molecule", "dna"))
    id_padding = _as_int(mapping.get("id_padding", 4), "id_padding", minimum=0)
    seq_wrap = _parse_seq_wrap(mapping.get("seq_wrap", 70))
    seed = _parse_seed(mapping.get("seed", False))

    sequences_raw = _as_sequence(_require(mapping, "sequences", "configuration"), "sequences")
    if not sequences_raw:
        raise ConfigError("'sequences' must contain at least one sequence group")

    sequences: list[SequenceSpec] = []
    seen: set[str] = set()
    for index, item in enumerate(sequences_raw):
        spec = _parse_sequence_spec(item, sequence_type, index)
        if spec.base_id in seen:
            raise ConfigError(f"Duplicate base_id '{spec.base_id}' in 'sequences'")
        seen.add(spec.base_id)
        sequences.append(spec)

    return Config(
        sequence_type=sequence_type,
        id_padding=id_padding,
        seq_wrap=seq_wrap,
        seed=seed,
        sequences=tuple(sequences),
    )
