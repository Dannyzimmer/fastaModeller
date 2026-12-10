"""GTF annotation formatting and writing."""

from __future__ import annotations

from pathlib import Path
from typing import IO

from ..alignment.fasta_catalog import FastaCatalog
from .builder import feature_order
from .models import AnnotationFeature


def _escape(value: object) -> str:
    return str(value).replace("\\", "\\\\").replace('"', '\\"')


def _attributes(feature: AnnotationFeature) -> str:
    group_id = feature.group_id
    transcript_id = f"{group_id}.t1"
    if feature.feature_type == "gene":
        values = [
            ("gene_id", group_id),
            ("gene_name", group_id),
            ("group", group_id),
            ("locus", feature.locus),
        ]
        if feature.n_queries is not None:
            values.append(("n_queries", str(feature.n_queries)))
        if feature.identity_target is not None:
            values.append(("identity_target", f"{feature.identity_target:.4f}"))
        if feature.gap_rate_target is not None:
            values.append(("gap_rate_target", f"{feature.gap_rate_target:.4f}"))
        if feature.variable_positions_target is not None:
            values.append(
                (
                    "variable_positions_target",
                    f"{feature.variable_positions_target:.4f}",
                )
            )
    elif feature.feature_type == "transcript":
        values = [
            ("gene_id", group_id),
            ("transcript_id", transcript_id),
            ("group", group_id),
        ]
    else:
        values = [
            ("gene_id", group_id),
            ("transcript_id", transcript_id),
            ("exon_number", "1"),
            ("group", group_id),
        ]
    return " ".join(f'{key} "{_escape(value)}";' for key, value in values)


def _format_feature(feature: AnnotationFeature) -> str:
    return "\t".join(
        [
            feature.seqid,
            feature.source,
            feature.feature_type,
            str(feature.start),
            str(feature.end),
            feature.score,
            feature.strand,
            feature.phase,
            _attributes(feature),
        ]
    )


def write_gtf(
    target: Path | str | IO[str] | None,
    features: list[AnnotationFeature],
    catalog: FastaCatalog,
) -> None:
    from ..output.writers import text_writer

    contig_order = {contig.name: index for index, contig in enumerate(catalog.contigs)}
    ordered = sorted(
        features,
        key=lambda feature: (
            contig_order.get(feature.seqid, len(contig_order)),
            feature.start,
            feature.end,
            feature.group_id,
            feature_order(feature),
        ),
    )
    with text_writer(target) as file:
        for feature in ordered:
            file.write(f"{_format_feature(feature)}\n")
