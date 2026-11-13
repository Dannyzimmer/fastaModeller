"""Persistent GUI session (recent files and associated output paths)."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from PyQt6.QtCore import QStandardPaths


class SessionStore:
    """Store the recent-file list in the user's application data directory."""

    def __init__(self, max_recent_files: int = 10) -> None:
        self.max_recent_files = max_recent_files
        self.path = self._session_path()
        self.recent_files: list[dict[str, Any]] = []
        self.load()

    @staticmethod
    def _session_path() -> Path:
        location = QStandardPaths.writableLocation(
            QStandardPaths.StandardLocation.AppConfigLocation
        )
        if not location:
            location = os.path.expanduser("~/.config/fastaModeller")
        return Path(location) / "session.json"

    def load(self) -> None:
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            recent = data.get("recent_files", [])
            if isinstance(recent, list):
                self.recent_files = [
                    entry
                    for entry in recent
                    if isinstance(entry, dict)
                    and os.path.exists(entry.get("config_path", ""))
                ]
        except (OSError, ValueError, TypeError):
            self.recent_files = []

    def save(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            payload = {"recent_files": self.recent_files}
            self.path.write_text(
                json.dumps(payload, indent=2, ensure_ascii=False),
                encoding="utf-8",
            )
        except OSError:
            pass

    def add(self, file_path: str, paths: dict[str, str], timestamp: str) -> None:
        absolute = os.path.abspath(file_path)
        entry = {"config_path": absolute, "timestamp": timestamp, **paths}
        self.recent_files = [
            item for item in self.recent_files if item.get("config_path") != absolute
        ]
        self.recent_files.insert(0, entry)
        self.recent_files = self.recent_files[: self.max_recent_files]
        self.save()

    def clear(self) -> None:
        self.recent_files.clear()
        self.save()

    def update_paths(self, file_path: str, paths: dict[str, str]) -> None:
        absolute = os.path.abspath(file_path)
        for entry in self.recent_files:
            if entry.get("config_path") == absolute:
                entry.update(paths)
                break
        self.save()
