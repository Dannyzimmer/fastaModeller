"""Sequence alphabets (DNA, RNA and protein) including IUPAC ambiguity codes."""

from __future__ import annotations

from dataclasses import dataclass

from ..errors import ConfigError

NUCLEOTIDE_AMBIGUOUS = frozenset("RYSWKMBDHVN")
PROTEIN_AMBIGUOUS = frozenset("BZXJ")


@dataclass(frozen=True)
class SequenceType:
    """Description of a residue alphabet.

    ``canonical`` symbols are the ones used by default compositions. ``ambiguous``
    symbols are accepted in user-provided sequences and can also be used in an
    explicit composition.
    """

    name: str
    canonical: frozenset[str]
    ambiguous: frozenset[str]
    nucleic: bool
    extra: frozenset[str] = frozenset()

    @property
    def allowed(self) -> frozenset[str]:
        return self.canonical | self.ambiguous | self.extra

    @property
    def gc_symbols(self) -> frozenset[str]:
        return frozenset("GC") if self.nucleic else frozenset()

    @property
    def gc_denominator(self) -> frozenset[str]:
        return self.canonical if self.nucleic else frozenset()

    def normalize(self, sequence: str) -> str:
        """Remove whitespace and normalize symbols to upper case."""
        return "".join(str(sequence).split()).upper()

    def validate(self, sequence: str, *, context: str = "sequence") -> None:
        """Raise :class:`ConfigError` if *sequence* contains invalid symbols."""
        invalid = sorted({symbol for symbol in sequence if symbol not in self.allowed})
        if invalid:
            raise ConfigError(
                f"{context} contains symbols outside the {self.name} alphabet: "
                f"{', '.join(invalid)}"
            )

    def default_weights(self) -> dict[str, float]:
        """Return a uniform composition over the canonical symbols."""
        size = len(self.canonical)
        return {symbol: 1.0 / size for symbol in sorted(self.canonical)}

    def sorted_symbols(self, symbols: set[str] | frozenset[str]) -> list[str]:
        """Sort symbols canonical-first, then ambiguous, then extras."""
        order = {symbol: index for index, symbol in enumerate(sorted(self.canonical))}
        ambiguous_order = {
            symbol: index for index, symbol in enumerate(sorted(self.ambiguous))
        }
        extra_order = {symbol: index for index, symbol in enumerate(sorted(self.extra))}

        def key(symbol: str) -> tuple[int, int]:
            if symbol in order:
                return (0, order[symbol])
            if symbol in ambiguous_order:
                return (1, ambiguous_order[symbol])
            return (2, extra_order.get(symbol, 0))

        return sorted(symbols, key=key)


DNA = SequenceType("dna", frozenset("ACGT"), NUCLEOTIDE_AMBIGUOUS, nucleic=True)
RNA = SequenceType("rna", frozenset("ACGU"), NUCLEOTIDE_AMBIGUOUS, nucleic=True)
PROTEIN = SequenceType(
    "protein",
    frozenset("ACDEFGHIKLMNPQRSTVWY"),
    PROTEIN_AMBIGUOUS,
    nucleic=False,
    extra=frozenset("UO*"),
)

_SEQUENCE_TYPES = {sequence_type.name: sequence_type for sequence_type in (DNA, RNA, PROTEIN)}


def get_sequence_type(name: str) -> SequenceType:
    """Return the sequence type registered under *name*."""
    try:
        return _SEQUENCE_TYPES[str(name).strip().lower()]
    except KeyError as exc:
        valid = ", ".join(sorted(_SEQUENCE_TYPES))
        raise ConfigError(f"Unknown molecule '{name}'. Valid values: {valid}") from exc
