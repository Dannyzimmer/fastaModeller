"""Tabular reports for synthetic alignments."""

from __future__ import annotations

from dataclasses import dataclass

from .models import GroupSpec
from .region_selector import GroupRegion
from .rows import GeneratedQuery
from .variation import VariationPlan


@dataclass(frozen=True)
class AlignmentSequenceReport:
    identifier: str
    group_id: str
    locus: str
    length: int
    aligned_length: int
    identity_observed: float
    gap_rate_observed: float
    deletions: int
    insertions: int
    gap_runs: int
    gap_len_min: int
    gap_len_mean: float
    gap_len_max: int


@dataclass(frozen=True)
class AlignmentGroupReport:
    group_id: str
    locus: str
    sequence_count: int
    region_length: int
    alignment_length: int
    identity_target: float
    identity_observed: float
    gap_rate_target: float
    gap_rate_observed: float
    variable_positions_target: float
    variable_positions_observed: float
    gap_runs: int
    deletions: int
    insertions: int
    gap_len_min: int
    gap_len_mean: float
    gap_len_max: int
    sequences: tuple[AlignmentSequenceReport, ...]


def _gap_lengths(query: GeneratedQuery) -> list[int]:
    return [
        event.length for event in query.gap_plan.deletions
    ] + [
        event.length for event in query.gap_plan.insertions
    ]


def _stats(lengths: list[int]) -> tuple[int, float, int]:
    if not lengths:
        return 0, 0.0, 0
    return min(lengths), sum(lengths) / len(lengths), max(lengths)


def observed_variable_positions(
    reference: str,
    variation: VariationPlan,
    queries: list[GeneratedQuery],
) -> float:
    """Compute the fraction of non-empty reference columns with >=2 alleles."""
    if not queries:
        return 0.0
    allele_bits: dict[str, int] = {}
    masks = [0] * len(reference)
    for query in queries:
        substitutions = variation.substitutions_for(query.sequence_index)
        deletions = query.gap_plan.deletions
        deletion_index = 0
        for position in range(len(reference)):
            while (
                deletion_index < len(deletions)
                and deletions[deletion_index].end <= position
            ):
                deletion_index += 1
            if (
                deletion_index < len(deletions)
                and deletions[deletion_index].start <= position < deletions[deletion_index].end
            ):
                continue
            residue = substitutions.get(position, reference[position])
            bit = allele_bits.get(residue)
            if bit is None:
                bit = 1 << len(allele_bits)
                allele_bits[residue] = bit
            masks[position] |= bit

    non_empty = sum(1 for mask in masks if mask)
    variable = sum(1 for mask in masks if mask.bit_count() > 1)
    return variable / non_empty if non_empty else 0.0


def build_group_report(
    group: GroupSpec,
    region: GroupRegion,
    reference: str,
    variation: VariationPlan,
    queries: list[GeneratedQuery],
) -> AlignmentGroupReport:
    locus = f"{region.contig}:{region.start + 1}-{region.end}"
    insertion_bases = sum(
        query.gap_plan.insertion_bases for query in queries
    )
    alignment_length = region.length + insertion_bases
    all_gap_lengths: list[int] = []
    sequence_reports: list[AlignmentSequenceReport] = []
    for query in queries:
        gap_lengths = _gap_lengths(query)
        all_gap_lengths.extend(gap_lengths)
        minimum, mean, maximum = _stats(gap_lengths)
        sequence_reports.append(
            AlignmentSequenceReport(
                identifier=query.identifier,
                group_id=group.group_id,
                locus=locus,
                length=len(query.ungapped_sequence),
                aligned_length=alignment_length,
                identity_observed=query.observed_identity,
                gap_rate_observed=query.observed_gap_fraction,
                deletions=query.gap_plan.deletion_bases,
                insertions=query.gap_plan.insertion_bases,
                gap_runs=len(gap_lengths),
                gap_len_min=minimum,
                gap_len_mean=mean,
                gap_len_max=maximum,
            )
        )

    gap_min, gap_mean, gap_max = _stats(all_gap_lengths)
    identity_mean = (
        sum(report.identity_observed for report in sequence_reports) / len(sequence_reports)
        if sequence_reports
        else 0.0
    )
    gap_rate_mean = (
        sum(report.gap_rate_observed for report in sequence_reports) / len(sequence_reports)
        if sequence_reports
        else 0.0
    )
    return AlignmentGroupReport(
        group_id=group.group_id,
        locus=locus,
        sequence_count=group.count,
        region_length=region.length,
        alignment_length=alignment_length,
        identity_target=group.identity,
        identity_observed=identity_mean,
        gap_rate_target=group.gap_rate,
        gap_rate_observed=gap_rate_mean,
        variable_positions_target=group.variable_positions,
        variable_positions_observed=observed_variable_positions(
            reference, variation, queries
        ),
        gap_runs=sum(report.gap_runs for report in sequence_reports),
        deletions=sum(report.deletions for report in sequence_reports),
        insertions=sum(report.insertions for report in sequence_reports),
        gap_len_min=gap_min,
        gap_len_mean=gap_mean,
        gap_len_max=gap_max,
        sequences=tuple(sequence_reports),
    )


def _indent(text: str) -> str:
    return f"\t{text}"


def format_alignment_report(seed: int, reports: list[AlignmentGroupReport]) -> list[str]:
    lines = ["SEED", _indent(str(seed)), "GROUP"]
    lines.append(
        _indent(
            "id\tlocus\tn\tregion_len\talignment_len\tidentity_target\t"
            "identity_observed\tgap_rate_target\tgap_rate_observed\t"
            "variable_positions_target\tvariable_positions_observed\tgap_runs\t"
            "deletions\tinsertions\tgap_len_min\tgap_len_mean\tgap_len_max"
        )
    )
    for report in reports:
        lines.append(
            _indent(
                "\t".join(
                    [
                        report.group_id,
                        report.locus,
                        str(report.sequence_count),
                        str(report.region_length),
                        str(report.alignment_length),
                        f"{report.identity_target:.4f}",
                        f"{report.identity_observed:.4f}",
                        f"{report.gap_rate_target:.4f}",
                        f"{report.gap_rate_observed:.4f}",
                        f"{report.variable_positions_target:.4f}",
                        f"{report.variable_positions_observed:.4f}",
                        str(report.gap_runs),
                        str(report.deletions),
                        str(report.insertions),
                        str(report.gap_len_min),
                        f"{report.gap_len_mean:.2f}",
                        str(report.gap_len_max),
                    ]
                )
            )
        )

    lines.append("SEQUENCES")
    lines.append(
        _indent(
            "id\tgroup\tlocus\tlength\taligned_length\tidentity_observed\t"
            "gap_rate_observed\tdeletions\tinsertions\tgap_runs\tgap_len_min\t"
            "gap_len_mean\tgap_len_max"
        )
    )
    for report in reports:
        for sequence in report.sequences:
            lines.append(
                _indent(
                    "\t".join(
                        [
                            sequence.identifier,
                            sequence.group_id,
                            sequence.locus,
                            str(sequence.length),
                            str(sequence.aligned_length),
                            f"{sequence.identity_observed:.4f}",
                            f"{sequence.gap_rate_observed:.4f}",
                            str(sequence.deletions),
                            str(sequence.insertions),
                            str(sequence.gap_runs),
                            str(sequence.gap_len_min),
                            f"{sequence.gap_len_mean:.2f}",
                            str(sequence.gap_len_max),
                        ]
                    )
                )
            )
    return lines
