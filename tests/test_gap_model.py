import random

import pytest

from fastamodeller.alignment import AlignmentConfigLoader
from fastamodeller.alignment.gap_model import _allocate_lengths, plan_gaps
from fastamodeller.errors import GenerationError


def make_group(**overrides):
    group = {
        "id": "G",
        "count": 3,
        "region_len": {"min": 100, "max": 100},
        "identity": 0.9,
        "gap_rate": 0.02,
        "gap_length": {"min": 1, "max": 5, "mean": 2},
        "variable_positions": 0.05,
    }
    group.update(overrides)
    return AlignmentConfigLoader({"groups": [group]}).load().groups[0]


def test_allocate_lengths_respects_bounds_and_total():
    rng = random.Random(1)
    lengths = _allocate_lengths(100, make_group().gap_length, rng)
    assert sum(lengths) == 100
    assert all(1 <= length <= 5 for length in lengths)
    assert 2 <= sum(lengths) / len(lengths) <= 5


def test_gap_plan_has_expected_totals():
    group = make_group(gap_rate=0.02, indel_deletion_fraction=0.5)
    plan = plan_gaps(1000, group, group.proportion, random.Random(2))
    assert plan.reference_length == 1000
    assert plan.gap_bases > 0
    assert plan.deletion_bases + plan.insertion_bases == plan.gap_bases
    assert sum(event.length for event in plan.deletions) == plan.deletion_bases
    assert sum(event.length for event in plan.insertions) == plan.insertion_bases
    assert plan.gap_fraction == pytest.approx(0.02, abs=0.005)


def test_deletions_do_not_overlap():
    group = make_group(gap_rate=0.2, gap_length={"min": 1, "max": 4, "mean": 2})
    plan = plan_gaps(500, group, group.proportion, random.Random(3))
    events = sorted(plan.deletions, key=lambda event: event.start)
    for previous, current in zip(events, events[1:], strict=False):
        assert previous.end <= current.start


def test_zero_gap_rate():
    group = make_group(gap_rate=0)
    plan = plan_gaps(100, group, group.proportion, random.Random(4))
    assert plan.deletions == ()
    assert plan.insertions == ()
    assert plan.gap_fraction == 0


def test_too_much_deletion_is_rejected():
    group = make_group(
        gap_rate=1.0,
        indel_deletion_fraction=1.0,
        gap_length={"min": 1, "max": 10, "mean": 2},
    )
    with pytest.raises(GenerationError):
        plan_gaps(100, group, group.proportion, random.Random(5))
