"""Assemble a query sequence from reference, substitutions and indels."""

from __future__ import annotations

from dataclasses import dataclass

from .gap_model import GapPlan
from .variation import VariationPlan


@dataclass(frozen=True)
class AssembledQuery:
    sequence: str
    observed_identity: float
    observed_gap_fraction: float
    length: int


def assemble_query(
    reference: str,
    variation: VariationPlan,
    gaps: GapPlan,
    sequence_index: int,
) -> AssembledQuery:
    """Build one ungapped query sequence and compute observed metrics."""
    substitutions = variation.substitutions_for(sequence_index)
    insertions_by_position: dict[int, list[str]] = {}
    for insertion in gaps.insertions:
        insertions_by_position.setdefault(insertion.position, []).append(insertion.sequence)

    output: list[str] = []
    deletion_index = 0
    deletions = gaps.deletions
    matches = 0
    reference_length = len(reference)
    position = 0

    while position <= reference_length:
        for inserted in insertions_by_position.get(position, ()):
            output.append(inserted)

        if position == reference_length:
            break

        if (
            deletion_index < len(deletions)
            and deletions[deletion_index].start == position
        ):
            deletion_end = deletions[deletion_index].end
            # Preserve insertions whose boundaries fall inside a deletion by
            # appending them at the end of the deleted block.
            for inside in range(position + 1, deletion_end):
                for inserted in insertions_by_position.get(inside, ()):
                    output.append(inserted)
            position = deletion_end
            deletion_index += 1
            continue

        residue = substitutions.get(position, reference[position])
        output.append(residue)
        if residue == reference[position]:
            matches += 1
        position += 1

    non_gap_reference = reference_length - gaps.deletion_bases
    observed_identity = matches / non_gap_reference if non_gap_reference else 0.0
    sequence = "".join(output)
    return AssembledQuery(
        sequence=sequence,
        observed_identity=observed_identity,
        observed_gap_fraction=gaps.gap_fraction,
        length=len(sequence),
    )
