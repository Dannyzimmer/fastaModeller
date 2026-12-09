"""Streaming extraction of reference regions from a FASTA file."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from ..config.alphabets import SequenceType
from ..errors import ConfigError
from .fasta_catalog import _header_id


@dataclass(frozen=True)
class RegionRequest:
    key: str
    contig: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class ReferenceSlice:
    key: str
    contig: str
    start: int
    end: int
    sequence: str


@dataclass(frozen=True)
class FastaRecord:
    identifier: str
    description: str
    sequence: str


def iter_fasta_records(
    path: Path,
    sequence_type: SequenceType,
) -> Iterator[FastaRecord]:
    """Iterate whole FASTA records while keeping one sequence in memory."""
    current_id: str | None = None
    current_description = ""
    chunks: list[str] = []
    seen: set[str] = set()

    def make_record() -> FastaRecord:
        if current_id is None:
            raise ConfigError("FASTA record has no identifier")
        sequence = "".join(chunks)
        if not sequence:
            raise ConfigError(f"FASTA record '{current_id}' is empty")
        sequence_type.validate(sequence, context=f"FASTA record '{current_id}'")
        return FastaRecord(current_id, current_description, sequence)

    try:
        with Path(path).open("r", encoding="utf-8") as file:
            for line_number, raw_line in enumerate(file, start=1):
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_id is not None:
                        yield make_record()
                    header = line[1:].strip()
                    if not header:
                        raise ConfigError(f"FASTA header is empty at line {line_number}")
                    parts = header.split(maxsplit=1)
                    current_id = parts[0]
                    current_description = parts[1] if len(parts) > 1 else ""
                    if current_id in seen:
                        raise ConfigError(
                            f"Duplicate FASTA record '{current_id}' at line {line_number}"
                        )
                    seen.add(current_id)
                    chunks = []
                else:
                    if current_id is None:
                        raise ConfigError(
                            f"FASTA sequence found before the first header at line {line_number}"
                        )
                    chunks.append(sequence_type.normalize(line))
            if current_id is not None:
                yield make_record()
    except OSError as exc:
        raise ConfigError(f"Could not read FASTA '{path}': {exc}") from exc

    if not seen:
        raise ConfigError(f"FASTA '{path}' does not contain any records")


def iter_regions(
    path: Path,
    requests: list[RegionRequest],
    sequence_type: SequenceType,
) -> Iterator[ReferenceSlice]:
    """Yield requested regions while reading the FASTA once.

    Requests are grouped by contig and processed in genomic order. Only one
    contig line and active region buffers are retained at a time.
    """
    if not requests:
        return
    keys = [request.key for request in requests]
    if len(keys) != len(set(keys)):
        raise ConfigError("Duplicate reference region keys")

    by_contig: dict[str, list[RegionRequest]] = defaultdict(list)
    for request in requests:
        if request.start < 0 or request.end <= request.start:
            raise ConfigError(f"Invalid reference region for '{request.key}'")
        by_contig[request.contig].append(request)
    for grouped_requests in by_contig.values():
        grouped_requests.sort(key=lambda request: (request.start, request.end))

    found: set[str] = set()

    try:
        with Path(path).open("r", encoding="utf-8") as file:
            current_contig: str | None = None
            contig_requests: list[RegionRequest] = []
            next_request = 0
            active: list[RegionRequest] = []
            buffers: dict[str, list[str]] = {}
            offset = 0

            for line_number, raw_line in enumerate(file, start=1):
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_contig is not None and contig_requests:
                        if next_request != len(contig_requests) or active:
                            raise ConfigError(
                                f"Contig '{current_contig}' ended before region extraction completed"
                            )
                    current_contig = _header_id(line)
                    contig_requests = by_contig.get(current_contig, [])
                    next_request = 0
                    active = []
                    buffers = {}
                    offset = 0
                    continue

                if current_contig is None:
                    raise ConfigError(
                        f"FASTA sequence found before the first header at line {line_number}"
                    )
                sequence = sequence_type.normalize(line)
                if not sequence:
                    continue
                line_start = offset
                line_end = offset + len(sequence)

                while next_request < len(contig_requests):
                    request = contig_requests[next_request]
                    if request.start >= line_end:
                        break
                    active.append(request)
                    buffers[request.key] = []
                    next_request += 1

                still_active: list[RegionRequest] = []
                for request in active:
                    overlap_start = max(request.start, line_start)
                    overlap_end = min(request.end, line_end)
                    if overlap_start < overlap_end:
                        buffers[request.key].append(
                            sequence[overlap_start - line_start : overlap_end - line_start]
                        )
                    if request.end <= line_end:
                        region = "".join(buffers.pop(request.key))
                        if len(region) != request.length:
                            raise ConfigError(
                                f"Could not extract complete region for '{request.key}'"
                            )
                        sequence_type.validate(
                            region, context=f"genome region '{request.key}'"
                        )
                        found.add(request.key)
                        yield ReferenceSlice(
                            key=request.key,
                            contig=request.contig,
                            start=request.start,
                            end=request.end,
                            sequence=region,
                        )
                    else:
                        still_active.append(request)
                active = still_active
                offset = line_end

            if current_contig is not None and contig_requests:
                if next_request != len(contig_requests) or active:
                    raise ConfigError(
                        f"Contig '{current_contig}' ended before region extraction completed"
                    )
    except OSError as exc:
        raise ConfigError(f"Could not read genome FASTA '{path}': {exc}") from exc

    missing = [request.key for request in requests if request.key not in found]
    if missing:
        raise ConfigError(
            "Reference regions could not be extracted: " + ", ".join(missing)
        )
