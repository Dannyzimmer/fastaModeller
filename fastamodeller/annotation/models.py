"""Format-neutral annotation models."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class AnnotationFeature:
    """A GFF3/GTF feature with format-neutral metadata."""

    seqid: str
    feature_type: str
    start: int
    end: int
    group_id: str
    locus: str
    n_queries: int | None = None
    identity_target: float | None = None
    gap_rate_target: float | None = None
    variable_positions_target: float | None = None
    source: str = "fastaModeller"
    score: str = "."
    strand: str = "+"
    phase: str = "."
