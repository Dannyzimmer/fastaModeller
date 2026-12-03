"""Identity and variable-position modelling for alignment groups."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass

from ..config.composition import Composition
from ..errors import ConfigError, GenerationError
from .models import GroupSpec


@dataclass(frozen=True)
class VariableColumn:
    position: int
    alternate: str
    carriers: int


@dataclass(frozen=True)
class DivergentColumn:
    position: int
    alternate: str


@dataclass(frozen=True)
class VariationPlan:
    reference_length: int
    sequence_count: int
    identity_target: float
    variable_positions_target: float
    variable_columns: tuple[VariableColumn, ...]
    divergent_columns: tuple[DivergentColumn, ...]

    def substitutions_for(self, sequence_index: int) -> dict[int, str]:
        substitutions = {
            column.position: column.alternate for column in self.divergent_columns
        }
        bit = 1 << sequence_index
        for column in self.variable_columns:
            if column.carriers & bit:
                substitutions[column.position] = column.alternate
        return substitutions


def _choose_alternate(
    reference: str,
    position: int,
    composition: Composition,
    rng: random.Random,
) -> str:
    symbols, weights = composition.alternatives(reference[position])
    if not symbols:
        raise GenerationError(
            "Cannot introduce substitutions when the composition has no alternative symbols"
        )
    return rng.choices(symbols, weights=weights, k=1)[0]


def create_variation_plan(
    reference: str,
    group: GroupSpec,
    composition: Composition,
    rng: random.Random,
) -> VariationPlan:
    """Plan fixed and variable substitution columns for a group."""
    reference_length = len(reference)
    sequence_count = group.count
    if sequence_count < 1:
        raise ConfigError("A group must contain at least one sequence")
    variable_count = min(
        reference_length,
        max(0, round(group.variable_positions * reference_length)),
    )
    if sequence_count == 1 and variable_count > 0:
        raise ConfigError("variable_positions must be 0 for a single-sequence group")

    target_mismatches = round(
        (1.0 - group.identity) * sequence_count * reference_length
    )
    if variable_count == 0:
        divergent_count = min(
            reference_length,
            max(0, round(target_mismatches / sequence_count)),
        )
        positions = rng.sample(range(reference_length), divergent_count)
        divergent = tuple(
            DivergentColumn(
                position=position,
                alternate=_choose_alternate(reference, position, composition, rng),
            )
            for position in sorted(positions)
        )
        return VariationPlan(
            reference_length=reference_length,
            sequence_count=sequence_count,
            identity_target=group.identity,
            variable_positions_target=group.variable_positions,
            variable_columns=(),
            divergent_columns=divergent,
        )

    minimum_mismatches = variable_count
    maximum_mismatches = reference_length * sequence_count - variable_count
    mismatches = target_mismatches
    if not minimum_mismatches <= mismatches <= maximum_mismatches:
        raise GenerationError(
            f"Group '{group.group_id}' has incompatible identity/variable parameters"
        )

    def fixed_range(total_mismatches: int) -> tuple[int, int]:
        minimum = max(
            0,
            math.ceil((total_mismatches - variable_count * (sequence_count - 1)) / sequence_count),
        )
        maximum = min(
            reference_length - variable_count,
            (total_mismatches - variable_count) // sequence_count,
        )
        return minimum, maximum

    minimum_fixed, maximum_fixed = fixed_range(mismatches)
    if minimum_fixed > maximum_fixed:
        # Integer rounding can make an otherwise feasible target impossible by
        # one or two mismatches. Find the closest feasible mismatch count.
        for delta in (1, -1, 2, -2):
            candidate = mismatches + delta
            if candidate < minimum_mismatches or candidate > maximum_mismatches:
                continue
            candidate_min, candidate_max = fixed_range(candidate)
            if candidate_min <= candidate_max:
                mismatches = candidate
                minimum_fixed, maximum_fixed = candidate_min, candidate_max
                break
        else:
            raise GenerationError(
                f"Group '{group.group_id}' has incompatible identity/variable parameters"
            )

    desired_fixed = round(
        (mismatches - variable_count * sequence_count / 2) / sequence_count
    )
    divergent_count = min(max(desired_fixed, minimum_fixed), maximum_fixed)
    variable_mismatches = mismatches - divergent_count * sequence_count
    if not variable_count <= variable_mismatches <= variable_count * (sequence_count - 1):
        raise GenerationError(
            f"Group '{group.group_id}' has incompatible identity/variable parameters"
        )

    base_carriers, remainder = divmod(variable_mismatches, variable_count)
    carrier_counts = [base_carriers] * variable_count
    for index in rng.sample(range(variable_count), remainder):
        carrier_counts[index] += 1
    if any(
        count < 1 or count > sequence_count - 1 for count in carrier_counts
    ):
        raise GenerationError(
            f"Group '{group.group_id}' has incompatible identity/variable parameters"
        )

    positions = rng.sample(
        range(reference_length),
        variable_count + divergent_count,
    )
    variable_positions = positions[:variable_count]
    divergent_positions = positions[variable_count:]

    variable_columns: list[VariableColumn] = []
    for position, carrier_count in zip(
        sorted(variable_positions), carrier_counts, strict=True
    ):
        carriers = 0
        for sequence_index in rng.sample(range(sequence_count), carrier_count):
            carriers |= 1 << sequence_index
        variable_columns.append(
            VariableColumn(
                position=position,
                alternate=_choose_alternate(reference, position, composition, rng),
                carriers=carriers,
            )
        )

    divergent_columns = tuple(
        DivergentColumn(
            position=position,
            alternate=_choose_alternate(reference, position, composition, rng),
        )
        for position in sorted(divergent_positions)
    )

    return VariationPlan(
        reference_length=reference_length,
        sequence_count=sequence_count,
        identity_target=group.identity,
        variable_positions_target=group.variable_positions,
        variable_columns=tuple(variable_columns),
        divergent_columns=divergent_columns,
    )
