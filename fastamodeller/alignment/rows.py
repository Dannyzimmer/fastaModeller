"""Construction of aligned FASTA rows for one group."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass

from .gap_model import GapPlan
from .variation import VariationPlan


@dataclass(frozen=True)
class GeneratedQuery:
    sequence_index: int
    identifier: str
    description: str
    ungapped_sequence: str
    gap_plan: GapPlan
    observed_identity: float
    observed_gap_fraction: float


@dataclass(frozen=True)
class AlignedRow:
    identifier: str
    description: str
    sequence: str


def _insertion_blocks(
    queries: list[GeneratedQuery],
) -> dict[int, list[tuple[int, str]]]:
    blocks: dict[int, list[tuple[int, str]]] = defaultdict(list)
    for query in sorted(queries, key=lambda item: item.sequence_index):
        for insertion in query.gap_plan.insertions:
            blocks[insertion.position].append(
                (query.sequence_index, insertion.sequence)
            )
    return blocks


def _reference_sequence(reference: str, blocks: dict[int, list[tuple[int, str]]]) -> str:
    output: list[str] = []
    for position in range(len(reference) + 1):
        for _, insertion in blocks.get(position, ()):
            output.append("-" * len(insertion))
        if position < len(reference):
            output.append(reference[position])
    return "".join(output)


def _query_sequence(
    reference: str,
    variation: VariationPlan,
    query: GeneratedQuery,
    blocks: dict[int, list[tuple[int, str]]],
) -> str:
    substitutions = variation.substitutions_for(query.sequence_index)
    deletions = query.gap_plan.deletions
    deletion_index = 0
    output: list[str] = []

    for position in range(len(reference) + 1):
        for owner, insertion in blocks.get(position, ()):
            if owner == query.sequence_index:
                output.append(insertion)
            else:
                output.append("-" * len(insertion))
        if position == len(reference):
            break

        while (
            deletion_index < len(deletions)
            and deletions[deletion_index].end <= position
        ):
            deletion_index += 1
        deleted = (
            deletion_index < len(deletions)
            and deletions[deletion_index].start <= position < deletions[deletion_index].end
        )
        output.append("-" if deleted else substitutions.get(position, reference[position]))

    return "".join(output)


def build_alignment_rows(
    reference: str,
    variation: VariationPlan,
    queries: list[GeneratedQuery],
    *,
    reference_row: AlignedRow | None = None,
) -> Iterator[AlignedRow]:
    """Yield the reference row (optional) and all query rows for a group."""
    blocks = _insertion_blocks(queries)
    if reference_row is not None:
        yield AlignedRow(
            identifier=reference_row.identifier,
            description=reference_row.description,
            sequence=_reference_sequence(reference, blocks),
        )
    for query in sorted(queries, key=lambda item: item.sequence_index):
        yield AlignedRow(
            identifier=query.identifier,
            description=query.description,
            sequence=_query_sequence(reference, variation, query, blocks),
        )
