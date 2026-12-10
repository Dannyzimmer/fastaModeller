"""GFF3 annotation formatting and writing."""

from __future__ import annotations

from pathlib import Path
from typing import IO
from urllib.parse import quote

from ..alignment.fasta_catalog import FastaCatalog
from .builder import feature_order
from .models import AnnotationFeature

_SAFE_ATTRIBUTE_CHARS = ":._-"


def _escape(value: object) -> str:
    return quote(str(value), safe=_SAFE_ATTRIBUTE_CHARS)


def _attributes(feature: AnnotationFeature) -> str:
    group_id = feature.group_id
    if feature.feature_type == "gene":
        values = {
            "ID": f"gene:{group_id}",
            "Name": group_id,
            "group": group_id,
            "locus": feature.locus,
        }
        if feature.n_queries is not None:
            values["n_queries"] = str(feature.n_queries)
        if feature.identity_target is not None:
            values["identity_target"] = f"{feature.identity_target:.4f}"
        if feature.gap_rate_target is not None:
            values["gap_rate_target"] = f"{feature.gap_rate_target:.4f}"
        if feature.variable_positions_target is not None:
            values["variable_positions_target"] = (
                f"{feature.variable_positions_target:.4f}"
            )
    elif feature.feature_type == "transcript":
        values = {
            "ID": f"transcript:{group_id}",
            "Parent": f"gene:{group_id}",
            "group": group_id,
        }
    else:
        values = {
            "ID": f"exon:{group_id}",
            "Parent": f"transcript:{group_id}",
            "group": group_id,
        }
    return ";".join(f"{key}={_escape(value)}" for key, value in values.items())


def _format_feature(feature: AnnotationFeature) -> str:
    feature_type = "mRNA" if feature.feature_type == "transcript" else feature.feature_type
    return "\t".join(
        [
            feature.seqid,
            feature.source,
            feature_type,
            str(feature.start),
            str(feature.end),
            feature.score,
            feature.strand,
            feature.phase,
            _attributes(feature),
        ]
    )


def write_gff3(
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
        file.write("##gff-version 3\n")
        for contig in catalog.contigs:
            file.write(f"##sequence-region {contig.name} 1 {contig.length}\n")
        for feature in ordered:
            file.write(f"{_format_feature(feature)}\n")
