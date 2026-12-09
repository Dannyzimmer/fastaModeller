"""Validation for FASTQ settings."""

from __future__ import annotations

from typing import Any

from ..config.alphabets import SequenceType
from ..config.parsing import as_float, as_int, as_mapping, as_sequence
from ..errors import ConfigError
from .models import FastqSettings, InsertSize, QualitySettings

_ENCODINGS = {"phred+33": 93, "phred+64": 62}


def _as_bool(value: Any, field: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in {"true", "yes", "1"}:
            return True
        if lowered in {"false", "no", "0"}:
            return False
    raise ConfigError(f"'{field}' must be a boolean")


def _quality_max(encoding: str) -> int:
    try:
        return _ENCODINGS[encoding]
    except KeyError as exc:
        valid = ", ".join(_ENCODINGS)
        raise ConfigError(f"'fastq.encoding' must be one of: {valid}") from exc


def _parse_quality(raw: Any, maximum: int) -> QualitySettings:
    if raw is None:
        return QualitySettings(mode="constant", value=min(30, maximum), maximum=maximum)
    if isinstance(raw, (int, float)) and not isinstance(raw, bool):
        value = as_int(raw, "fastq.quality", minimum=0)
        if value > maximum:
            raise ConfigError(f"'fastq.quality' must be between 0 and {maximum}")
        return QualitySettings(mode="constant", value=value, maximum=maximum)

    mapping = as_mapping(raw, "fastq.quality")
    mode = str(mapping.get("mode", "")).strip().lower()
    if not mode:
        if mapping.get("scores") is not None:
            mode = "profile"
        elif mapping.get("mean") is not None:
            mode = "normal"
        elif mapping.get("min") is not None or mapping.get("max") is not None:
            mode = "uniform"
        else:
            mode = "constant"

    if mode == "constant":
        value = as_int(mapping.get("value", 30), "fastq.quality.value", minimum=0)
        if value > maximum:
            raise ConfigError(f"'fastq.quality.value' must be between 0 and {maximum}")
        return QualitySettings(mode=mode, value=value, maximum=maximum)

    if mode == "profile":
        raw_scores = as_sequence(mapping.get("scores"), "fastq.quality.scores")
        if not raw_scores:
            raise ConfigError("'fastq.quality.scores' cannot be empty")
        scores = tuple(
            as_int(score, "fastq.quality.scores", minimum=0) for score in raw_scores
        )
        if any(score > maximum for score in scores):
            raise ConfigError(
                f"'fastq.quality.scores' values must be between 0 and {maximum}"
            )
        return QualitySettings(mode=mode, scores=scores, maximum=maximum)

    if mode == "uniform":
        minimum = as_int(mapping.get("min", 0), "fastq.quality.min", minimum=0)
        top = as_int(mapping.get("max", maximum), "fastq.quality.max", minimum=0)
        if minimum > top or top > maximum:
            raise ConfigError(
                f"'fastq.quality' must satisfy 0 <= min <= max <= {maximum}"
            )
        return QualitySettings(
            mode=mode,
            minimum=minimum,
            maximum=top,
        )

    if mode == "normal":
        mean = as_float(mapping.get("mean", 35), "fastq.quality.mean")
        sd = as_float(mapping.get("sd", 3), "fastq.quality.sd", minimum=0.0)
        minimum = as_int(mapping.get("min", 0), "fastq.quality.min", minimum=0)
        top = as_int(mapping.get("max", maximum), "fastq.quality.max", minimum=0)
        if minimum > top or top > maximum or not minimum <= mean <= top:
            raise ConfigError(
                f"'fastq.quality' must satisfy 0 <= min <= mean <= max <= {maximum}"
            )
        return QualitySettings(
            mode=mode,
            minimum=minimum,
            maximum=top,
            mean=mean,
            sd=sd,
        )

    raise ConfigError(
        "'fastq.quality.mode' must be constant, profile, uniform or normal"
    )


def parse_fastq_settings(
    raw: Any, sequence_type: SequenceType | None = None
) -> FastqSettings | None:
    if raw is None:
        return None
    mapping = as_mapping(raw, "fastq")
    encoding = str(mapping.get("encoding", "phred+33")).strip().lower()
    maximum = _quality_max(encoding)
    quality = _parse_quality(mapping.get("quality"), maximum)
    read_length_raw = mapping.get("read_length")
    cycles_raw = mapping.get("cycles")
    read_length_present = read_length_raw is not None and read_length_raw is not False
    cycles_present = cycles_raw is not None and cycles_raw is not False
    if (
        read_length_present
        and cycles_present
        and as_int(read_length_raw, "fastq.read_length", minimum=1)
        != as_int(cycles_raw, "fastq.cycles", minimum=1)
    ):
        raise ConfigError("'fastq.read_length' and 'fastq.cycles' must match")
    length_raw = cycles_raw if cycles_present else read_length_raw
    read_length = (
        as_int(length_raw, "fastq.cycles", minimum=1)
        if length_raw is not None and length_raw is not False
        else None
    )
    paired_end = _as_bool(mapping.get("paired_end", False), "fastq.paired_end")
    pairs_per_sequence = as_int(
        mapping.get("pairs_per_sequence", 1),
        "fastq.pairs_per_sequence",
        minimum=1,
    )
    simulate_errors = _as_bool(
        mapping.get("simulate_errors", False),
        "fastq.simulate_errors",
    )
    insert_size = None

    if paired_end:
        if read_length is None:
            raise ConfigError("'fastq.read_length' is required for paired-end data")
        raw_insert = mapping.get("insert_size")
        if raw_insert is None:
            default_min = read_length
            default_max = max(read_length * 2, read_length)
            insert_size = InsertSize(
                minimum=default_min,
                maximum=default_max,
                mean=(default_min + default_max) / 2,
            )
        else:
            insert_mapping = as_mapping(raw_insert, "fastq.insert_size")
            minimum = as_int(
                insert_mapping.get("min", read_length),
                "fastq.insert_size.min",
                minimum=1,
            )
            top = as_int(
                insert_mapping.get("max", max(read_length * 2, read_length)),
                "fastq.insert_size.max",
                minimum=1,
            )
            mean = as_float(
                insert_mapping.get("mean", (minimum + top) / 2),
                "fastq.insert_size.mean",
                minimum=1.0,
            )
            if minimum > top or not minimum <= mean <= top:
                raise ConfigError(
                    "'fastq.insert_size' must satisfy min <= mean <= max"
                )
            has_adapter = bool(
                mapping.get("adapter_3prime") is not None
                and str(mapping.get("adapter_3prime")).strip()
            )
            if minimum < read_length and not has_adapter:
                raise ConfigError(
                    "'fastq.insert_size.min' cannot be lower than read_length "
                    "unless adapter_3prime is configured"
                )
            insert_size = InsertSize(minimum=minimum, maximum=top, mean=mean)

    adapter_raw = mapping.get("adapter_3prime")
    adapter = None
    if adapter_raw is not None and str(adapter_raw).strip():
        if read_length is None:
            raise ConfigError("'fastq.cycles' is required when adapter_3prime is used")
        adapter = str(adapter_raw)
        if sequence_type is not None:
            adapter = sequence_type.normalize(adapter)
            sequence_type.validate(adapter, context="fastq.adapter_3prime")
        else:
            adapter = adapter.upper()
        if not adapter:
            raise ConfigError("'fastq.adapter_3prime' cannot be empty")

    return FastqSettings(
        quality=quality,
        read_length=read_length,
        paired_end=paired_end,
        insert_size=insert_size,
        pairs_per_sequence=pairs_per_sequence,
        simulate_errors=simulate_errors,
        encoding=encoding,
        adapter_3prime=adapter,
    )
