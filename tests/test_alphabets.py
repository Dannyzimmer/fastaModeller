import pytest

from fastamodeller.config.alphabets import DNA, PROTEIN, RNA, get_sequence_type
from fastamodeller.config.composition import Composition
from fastamodeller.errors import ConfigError


def test_molecule_aliases_are_case_insensitive():
    assert get_sequence_type("DNA") is DNA
    assert get_sequence_type("rna") is RNA
    assert get_sequence_type("Protein") is PROTEIN


def test_unknown_molecule():
    with pytest.raises(ConfigError):
        get_sequence_type("unknown")


@pytest.mark.parametrize(
    ("sequence_type", "valid", "invalid"),
    [
        (DNA, "ACGTNRY", "ACGUZ"),
        (RNA, "ACGUNRY", "ACGTZ"),
        (PROTEIN, "ACDEFGHIKLMNPQRSTVWYBZXJUO", "ACD1"),
    ],
)
def test_validate_symbols(sequence_type, valid, invalid):
    sequence_type.validate(valid)
    with pytest.raises(ConfigError):
        sequence_type.validate(invalid)


def test_composition_rejects_non_positive_weights():
    with pytest.raises(ConfigError):
        Composition({"A": 1, "C": 0})
    with pytest.raises(ConfigError):
        Composition({"A": 1, "C": -1})


def test_composition_merges_uppercase_duplicates():
    composition = Composition({"a": 1, "A": 2})
    assert composition.symbols == ("A",)
    assert composition.weights["A"] == 3
