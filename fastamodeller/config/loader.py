"""Configuration file loading."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from ..errors import ConfigError
from .models import Config
from .validation import parse_config


class ConfigLoader:
    """Load a configuration from a JSON file, path or mapping."""

    def __init__(self, source: str | Path | Mapping[str, Any]) -> None:
        self._source = source

    def load(self) -> Config:
        return parse_config(self._read())

    def _read(self) -> Any:
        source = self._source
        if isinstance(source, Mapping):
            return source
        if isinstance(source, (str, Path)):
            path = Path(source)
            try:
                with path.open("r", encoding="utf-8") as file:
                    return json.load(file)
            except FileNotFoundError as exc:
                raise ConfigError(f"Configuration file not found: {path}") from exc
            except json.JSONDecodeError as exc:
                raise ConfigError(
                    f"Invalid JSON in '{path}' at line {exc.lineno}, column {exc.colno}: "
                    f"{exc.msg}"
                ) from exc
            except OSError as exc:
                raise ConfigError(f"Could not read configuration file '{path}': {exc}") from exc
        raise ConfigError(
            "The configuration source must be a path or a mapping, "
            f"not {type(source).__name__}"
        )
