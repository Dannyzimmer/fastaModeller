"""Models for FASTQ generation."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class QualitySettings:
    mode: str = "constant"
    value: int = 30
    scores: tuple[int, ...] = ()
    minimum: int = 0
    maximum: int = 93
    mean: float = 35.0
    sd: float = 3.0


@dataclass(frozen=True)
class InsertSize:
    minimum: int
    maximum: int
    mean: float


@dataclass(frozen=True)
class FastqSettings:
    quality: QualitySettings = field(default_factory=QualitySettings)
    read_length: int | None = None
    paired_end: bool = False
    insert_size: InsertSize | None = None
    pairs_per_sequence: int = 1
    simulate_errors: bool = False
    encoding: str = "phred+33"
    adapter_3prime: str | None = None

    @property
    def cycles(self) -> int | None:
        return self.read_length

    @property
    def quality_offset(self) -> int:
        return 64 if self.encoding == "phred+64" else 33

    def to_dict(self) -> dict[str, object]:
        quality: dict[str, object] = {"mode": self.quality.mode}
        if self.quality.mode == "constant":
            quality["value"] = self.quality.value
        elif self.quality.mode == "profile":
            quality["scores"] = list(self.quality.scores)
        elif self.quality.mode == "uniform":
            quality["min"] = self.quality.minimum
            quality["max"] = self.quality.maximum
        elif self.quality.mode == "normal":
            quality["mean"] = self.quality.mean
            quality["sd"] = self.quality.sd
            quality["min"] = self.quality.minimum
            quality["max"] = self.quality.maximum

        result: dict[str, object] = {
            "quality": quality,
            "cycles": self.read_length,
            "paired_end": self.paired_end,
            "pairs_per_sequence": self.pairs_per_sequence,
            "simulate_errors": self.simulate_errors,
            "encoding": self.encoding,
        }
        if self.insert_size is not None:
            result["insert_size"] = {
                "min": self.insert_size.minimum,
                "max": self.insert_size.maximum,
                "mean": self.insert_size.mean,
            }
        if self.adapter_3prime is not None:
            result["adapter_3prime"] = self.adapter_3prime
        return result


@dataclass(frozen=True)
class FastqRecord:
    identifier: str
    sequence: str
    quality_scores: tuple[int, ...]
    description: str = ""
    read_number: int = 1


def default_fastq_settings() -> FastqSettings:
    return FastqSettings()
