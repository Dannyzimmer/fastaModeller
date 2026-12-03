"""Lightweight FASTA catalog: contig names and lengths only."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..errors import ConfigError


@dataclass(frozen=True)
class ContigInfo:
    name: str
    length: int


def _header_id(header: str) -> str:
    text = header[1:].strip()
    if not text:
        raise ConfigError("FASTA header is empty")
    return text.split()[0]


class FastaCatalog:
    """Index of contigs without retaining sequence data."""

    def __init__(self, contigs: tuple[ContigInfo, ...]) -> None:
        self.contigs = contigs
        self._by_name = {contig.name: contig for contig in contigs}

    @classmethod
    def scan(cls, path: Path, *, allow_empty: bool = False) -> FastaCatalog:
        contigs: list[ContigInfo] = []
        seen: set[str] = set()
        current_name: str | None = None
        current_length = 0

        try:
            with Path(path).open("r", encoding="utf-8") as file:
                for line_number, raw_line in enumerate(file, start=1):
                    line = raw_line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        if current_name is not None:
                            contigs.append(ContigInfo(current_name, current_length))
                        current_name = _header_id(line)
                        if current_name in seen:
                            raise ConfigError(
                                f"Duplicate FASTA contig '{current_name}' at line {line_number}"
                            )
                        seen.add(current_name)
                        current_length = 0
                    else:
                        if current_name is None:
                            raise ConfigError(
                                f"FASTA sequence found before the first header at line {line_number}"
                            )
                        current_length += len("".join(line.split()))
                if current_name is not None:
                    contigs.append(ContigInfo(current_name, current_length))
        except OSError as exc:
            raise ConfigError(f"Could not read genome FASTA '{path}': {exc}") from exc

        if not contigs:
            raise ConfigError(f"Genome FASTA '{path}' does not contain any contigs")
        empty = [contig.name for contig in contigs if contig.length == 0]
        if empty and not allow_empty:
            raise ConfigError(
                "Genome FASTA contains empty contigs: " + ", ".join(empty)
            )
        return cls(tuple(contigs))

    @property
    def total_length(self) -> int:
        return sum(contig.length for contig in self.contigs)

    def names(self) -> tuple[str, ...]:
        return tuple(contig.name for contig in self.contigs)

    def to_dict(self) -> dict[str, object]:
        return {
            "count": len(self.contigs),
            "total_length": self.total_length,
            "contigs": [
                {"name": contig.name, "length": contig.length}
                for contig in self.contigs
            ],
        }

    def length(self, name: str) -> int:
        try:
            return self._by_name[name].length
        except KeyError as exc:
            raise ConfigError(f"Contig '{name}' is not present in the genome FASTA") from exc

    def get(self, name: str) -> ContigInfo:
        try:
            return self._by_name[name]
        except KeyError as exc:
            raise ConfigError(f"Contig '{name}' is not present in the genome FASTA") from exc
