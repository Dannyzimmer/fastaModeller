"""FASTA, report and configuration writers."""

from __future__ import annotations

import json
import os
import sys
import tempfile
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import IO

from ..config.models import Config
from ..errors import OutputError
from ..generation.models import SequenceRecord


@contextmanager
def atomic_text_writer(path: Path) -> Iterator[IO[str]]:
    """Write a text file atomically using a temporary file in the same directory."""
    path = Path(path)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise OutputError(f"Could not create output directory '{path.parent}': {exc}") from exc

    temporary_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="\n",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as file:
            temporary_path = Path(file.name)
            yield file
        os.replace(temporary_path, path)
        temporary_path = None
    except OSError as exc:
        raise OutputError(f"Could not write output file '{path}': {exc}") from exc
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


@contextmanager
def text_writer(target: Path | str | IO[str] | None) -> Iterator[IO[str]]:
    """Yield a writable text stream for a path, stream or stdout."""
    if target is None:
        yield sys.stdout
        return
    if isinstance(target, (str, Path)):
        with atomic_text_writer(Path(target)) as file:
            yield file
        return
    yield target


def wrap_sequence(sequence: str, width: int | None) -> str:
    """Wrap *sequence* at *width*, or return it unchanged when width is false."""
    if width is None or width <= 0:
        return sequence
    return "\n".join(sequence[index : index + width] for index in range(0, len(sequence), width))


def sequence_id(base_id: str, index: int, padding: int) -> str:
    return f"{base_id}{str(index).rjust(padding, '0')}"


def format_fasta_record(record: SequenceRecord, padding: int, wrap: int | None) -> str:
    entry = FastaEntry(
        identifier=sequence_id(record.base_id, record.index, padding),
        description=f"[length={len(record.sequence)}]",
        sequence=record.sequence,
    )
    return format_fasta_entry(entry, wrap)


@dataclass(frozen=True)
class FastaEntry:
    """A generic FASTA entry with free-form NCBI-style metadata."""

    identifier: str
    sequence: str
    description: str = ""


def format_fasta_entry(entry: FastaEntry, wrap: int | None) -> str:
    header = f">{entry.identifier}"
    if entry.description:
        header += f" {entry.description}"
    return f"{header}\n{wrap_sequence(entry.sequence, wrap)}\n"


def write_lines(lines: Iterable[str], target: Path | str | IO[str] | None) -> None:
    with text_writer(target) as file:
        for line in lines:
            file.write(f"{line}\n")


def write_config(config: Config, target: Path | str | IO[str] | None) -> None:
    content = json.dumps(config.to_dict(), indent=4, ensure_ascii=False)
    with text_writer(target) as file:
        file.write(f"{content}\n")
