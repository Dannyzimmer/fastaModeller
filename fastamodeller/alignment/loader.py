"""Load alignment configuration from JSON files, streams or mappings."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any, TextIO

from ..errors import ConfigError
from .models import AlignmentConfig
from .validation import parse_alignment_config


class AlignmentConfigLoader:
    """Load a synthetic alignment configuration."""

    def __init__(self, source: str | Path | Mapping[str, Any] | TextIO) -> None:
        self._source = source

    def load(self) -> AlignmentConfig:
        raw, base_dir = self._read()
        return parse_alignment_config(raw, base_dir=base_dir)

    def _read(self) -> tuple[Any, Path]:
        source = self._source
        if isinstance(source, Mapping):
            return source, Path.cwd()
        if isinstance(source, (str, Path)):
            path = Path(source)
            base_dir = path.resolve().parent
            try:
                with path.open("r", encoding="utf-8") as file:
                    return json.load(file), base_dir
            except FileNotFoundError as exc:
                raise ConfigError(f"Configuration file not found: {path}") from exc
            except json.JSONDecodeError as exc:
                raise ConfigError(
                    f"Invalid JSON in '{path}' at line {exc.lineno}, column {exc.colno}: "
                    f"{exc.msg}"
                ) from exc
            except OSError as exc:
                raise ConfigError(f"Could not read configuration file '{path}': {exc}") from exc
        if hasattr(source, "read"):
            name = getattr(source, "name", "<stdin>")
            base_dir = (
                Path(name).resolve().parent
                if isinstance(name, str) and name not in {"<stdin>", "-"}
                else Path.cwd()
            )
            try:
                return json.load(source), base_dir
            except json.JSONDecodeError as exc:
                raise ConfigError(
                    f"Invalid JSON in '{name}' at line {exc.lineno}, column {exc.colno}: "
                    f"{exc.msg}"
                ) from exc
            except OSError as exc:
                raise ConfigError(f"Could not read configuration from '{name}': {exc}") from exc
        raise ConfigError(
            "The configuration source must be a path, a text stream or a mapping, "
            f"not {type(source).__name__}"
        )
