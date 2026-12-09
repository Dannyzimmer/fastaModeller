"""Atomic FASTQ writers."""

from __future__ import annotations

import gzip
import os
import tempfile
from pathlib import Path
from typing import IO

from ..errors import OutputError
from .models import FastqRecord, FastqSettings


def format_fastq_record(record: FastqRecord, offset: int = 33) -> str:
    if len(record.sequence) != len(record.quality_scores):
        raise OutputError(
            f"FASTQ record '{record.identifier}' has a sequence/quality length mismatch"
        )
    quality = "".join(chr(score + offset) for score in record.quality_scores)
    header = f"@{record.identifier}"
    if record.description:
        header += f" {record.description}"
    return f"{header}\n{record.sequence}\n+\n{quality}\n"


class FastqOutput:
    """Write one FASTQ file atomically, optionally gzip-compressed."""

    def __init__(self, path: Path, settings: FastqSettings) -> None:
        self.path = Path(path)
        self.settings = settings
        self._temporary: Path | None = None
        self._handle: IO[str] | None = None
        self._compressed = self.path.suffix.lower() == ".gz"

    def __enter__(self) -> FastqOutput:
        self.open()
        return self

    def __exit__(self, exc_type, exc, traceback) -> None:
        if exc_type is None:
            self.commit()
        else:
            self.abort()

    def open(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            temporary = tempfile.NamedTemporaryFile(
                mode="wb",
                dir=self.path.parent,
                prefix=f".{self.path.name}.",
                suffix=".tmp",
                delete=False,
            )
            self._temporary = Path(temporary.name)
            temporary.close()
            if self._compressed:
                self._handle = gzip.open(
                    self._temporary,
                    mode="wt",
                    encoding="utf-8",
                    newline="\n",
                )
            else:
                self._handle = self._temporary.open(
                    "w",
                    encoding="utf-8",
                    newline="\n",
                )
        except OSError as exc:
            self.abort()
            raise OutputError(f"Could not open FASTQ output '{self.path}': {exc}") from exc

    def write(self, record: FastqRecord) -> None:
        if self._handle is None:
            raise OutputError("FASTQ output is not open")
        self._handle.write(format_fastq_record(record, self.settings.quality_offset))

    def commit(self) -> None:
        if self._handle is None or self._temporary is None:
            return
        try:
            self._handle.close()
            self._handle = None
            os.replace(self._temporary, self.path)
            self._temporary = None
        except OSError as exc:
            self.abort()
            raise OutputError(f"Could not write FASTQ output '{self.path}': {exc}") from exc

    def abort(self) -> None:
        if self._handle is not None:
            try:
                self._handle.close()
            except OSError:
                pass
            self._handle = None
        if self._temporary is not None:
            self._temporary.unlink(missing_ok=True)
            self._temporary = None
