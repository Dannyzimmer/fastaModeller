import random
from collections import Counter

import pytest

from fastamodeller.alignment import AlignmentConfigLoader
from fastamodeller.alignment.assembler import assemble_query
from fastamodeller.alignment.gap_model import plan_gaps
from fastamodeller.alignment.variation import create_variation_plan
from fastamodeller.errors import ConfigError


def make_group(**overrides):
    group = {
        "id": "G",
        "count": 5,
        "region_len": {"min": 1000, "max": 1000},
        "identity": 0.9,
        "gap_rate": 0,
        "variable_positions": 0.1,
    }
    group.update(overrides)
    return AlignmentConfigLoader({"groups": [group]}).load().groups[0]


def test_identity_and_variable_positions_are_close_to_targets():
    reference = "ACGT" * 250
    group = make_group()
    rng = random.Random(8)
    plan = create_variation_plan(reference, group, group.proportion, rng)
    queries = []
    identities = []
    gaps = plan_gaps(len(reference), group, group.proportion, rng)
    for index in range(group.count):
        query = assemble_query(reference, plan, gaps, index)
        queries.append(query.sequence)
        identities.append(query.observed_identity)

    assert len(plan.variable_columns) == 100
    assert sum(identities) / len(identities) == pytest.approx(0.9, abs=0.03)
    variable_columns = sum(
        1
        for column in zip(*queries, strict=False)
        if len(Counter(column)) > 1
    )
    assert variable_columns == len(plan.variable_columns)


def test_zero_variable_positions_are_monomorphic():
    reference = "ACGT" * 250
    group = make_group(variable_positions=0)
    plan = create_variation_plan(reference, group, group.proportion, random.Random(9))
    gaps = plan_gaps(len(reference), group, group.proportion, random.Random(9))
    queries = [
        assemble_query(reference, plan, gaps, index).sequence
        for index in range(group.count)
    ]
    assert all(sequence == queries[0] for sequence in queries)


def test_single_sequence_with_variable_positions_is_rejected_by_config():
    with pytest.raises(ConfigError, match="count is 1"):
        AlignmentConfigLoader(
            {
                "groups": [
                    {
                        "id": "G",
                        "count": 1,
                        "region_len": {"min": 40, "max": 40},
                        "identity": 0.9,
                        "variable_positions": 0.1,
                    }
                ]
            }
        ).load()
