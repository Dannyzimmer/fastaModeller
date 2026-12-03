"""Gap and indel planning for synthetic alignments."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass

from ..config.composition import Composition
from ..errors import GenerationError
from .models import GapLength, GroupSpec


@dataclass(frozen=True)
class DeletionEvent:
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class InsertionEvent:
    position: int
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class GapPlan:
    deletions: tuple[DeletionEvent, ...]
    insertions: tuple[InsertionEvent, ...]
    reference_length: int
    deletion_bases: int
    insertion_bases: int
    alignment_length: int
    gap_fraction: float

    @property
    def gap_bases(self) -> int:
        return self.deletion_bases + self.insertion_bases


def _allocate_lengths(
    total: int, gap_length: GapLength, rng: random.Random
) -> list[int]:
    """Split *total* bases into gap runs respecting min/max and mean."""
    if total <= 0:
        return []
    minimum = gap_length.minimum
    maximum = gap_length.maximum
    if total < minimum:
        raise GenerationError(
            f"Cannot create a gap of at least {minimum} bases from a total of {total}"
        )
    minimum_runs = math.ceil(total / maximum)
    maximum_runs = total // minimum
    if minimum_runs > maximum_runs:
        raise GenerationError(
            f"Cannot split {total} gap bases into runs of {minimum}-{maximum} bases"
        )
    target_runs = max(1, round(total / gap_length.mean))
    n_runs = min(max(target_runs, minimum_runs), maximum_runs)
    lengths = [minimum] * n_runs
    extra = total - n_runs * minimum
    capacities = [maximum - minimum] * n_runs
    suffix = [0] * (n_runs + 1)
    for index in range(n_runs - 1, -1, -1):
        suffix[index] = suffix[index + 1] + capacities[index]

    for index in range(n_runs - 1):
        minimum_add = max(0, extra - suffix[index + 1])
        maximum_add = min(capacities[index], extra)
        if maximum_add < minimum_add:
            raise GenerationError("Could not allocate gap lengths")
        add = (
            rng.randint(minimum_add, maximum_add)
            if maximum_add > minimum_add
            else maximum_add
        )
        lengths[index] += add
        extra -= add
    lengths[-1] += extra
    if any(length < minimum or length > maximum for length in lengths):
        raise GenerationError("Could not allocate gap lengths within the requested bounds")
    return lengths


def _place_deletions(
    lengths: list[int], reference_length: int, rng: random.Random
) -> tuple[DeletionEvent, ...]:
    total = sum(lengths)
    slack_total = reference_length - total
    if slack_total < 0:
        raise GenerationError("Deletions exceed the reference region length")
    n_runs = len(lengths)
    if n_runs == 0:
        return ()

    # Distribute the slack among n_runs + 1 intervals. Choosing separators in
    # a sequence of slack+n positions is equivalent to a random composition.
    separators = sorted(rng.sample(range(slack_total + n_runs), n_runs))
    slack = []
    previous = -1
    for separator in separators:
        slack.append(separator - previous - 1)
        previous = separator
    slack.append(slack_total + n_runs - 1 - previous)

    events: list[DeletionEvent] = []
    position = slack[0]
    for index, length in enumerate(lengths):
        events.append(DeletionEvent(start=position, end=position + length))
        position += length + slack[index + 1]
    return tuple(events)


def plan_gaps(
    reference_length: int,
    group: GroupSpec,
    composition: Composition,
    rng: random.Random,
) -> GapPlan:
    """Create a deletion/insertion plan for one query sequence."""
    gap_rate = group.gap_rate
    if gap_rate == 0:
        return GapPlan(
            deletions=(),
            insertions=(),
            reference_length=reference_length,
            deletion_bases=0,
            insertion_bases=0,
            alignment_length=reference_length,
            gap_fraction=0.0,
        )

    deletion_fraction = group.indel_deletion_fraction
    denominator = 1.0 - gap_rate * (1.0 - deletion_fraction)
    if denominator <= 0:
        raise GenerationError(
            f"Gap parameters for group '{group.group_id}' are not feasible"
        )
    total_gap_bases = max(1, round(gap_rate * reference_length / denominator))
    deletion_bases = round(deletion_fraction * total_gap_bases)
    insertion_bases = total_gap_bases - deletion_bases
    if deletion_bases >= reference_length:
        raise GenerationError(
            f"Gap parameters for group '{group.group_id}' delete the entire reference region"
        )

    deletion_lengths = _allocate_lengths(
        deletion_bases, group.gap_length, rng
    )
    insertion_lengths = _allocate_lengths(
        insertion_bases, group.gap_length, rng
    )
    deletions = _place_deletions(deletion_lengths, reference_length, rng)

    insertions: list[InsertionEvent] = []
    for length in insertion_lengths:
        position = rng.randint(0, reference_length)
        insertions.append(
            InsertionEvent(
                position=position,
                sequence=composition.sample(rng, length),
            )
        )
    insertions.sort(key=lambda event: event.position)

    alignment_length = reference_length + insertion_bases
    gap_fraction = (
        (deletion_bases + insertion_bases) / alignment_length
        if alignment_length
        else 0.0
    )
    return GapPlan(
        deletions=deletions,
        insertions=tuple(insertions),
        reference_length=reference_length,
        deletion_bases=deletion_bases,
        insertion_bases=insertion_bases,
        alignment_length=alignment_length,
        gap_fraction=gap_fraction,
    )
