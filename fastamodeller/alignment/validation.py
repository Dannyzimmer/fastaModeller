"""Validation for synthetic alignment configuration."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from ..config.alphabets import SequenceType, get_sequence_type
from ..config.parsing import (
    as_float,
    as_fraction,
    as_int,
    as_mapping,
    as_sequence,
    parse_composition,
    parse_seed,
    parse_seq_wrap,
    require,
)
from ..config.validation import parse_sequence_spec
from ..errors import ConfigError
from ..fastq.validation import parse_fastq_settings
from .models import (
    AlignmentConfig,
    GapLength,
    GenomeSpec,
    GroupSpec,
    Locus,
    RegionLength,
)

_GROUP_ID_RE = re.compile(r"^[A-Za-z0-9_.:-]+$")


def _parse_region_length(raw: Any, context: str) -> RegionLength:
    mapping = as_mapping(raw, context)
    minimum = as_int(
        mapping.get("min", require(mapping, "min", context)),
        f"{context}.min",
        minimum=1,
    )
    maximum = as_int(
        mapping.get("max", require(mapping, "max", context)),
        f"{context}.max",
        minimum=1,
    )
    if minimum > maximum:
        raise ConfigError(f"'{context}.min' cannot be greater than max")
    return RegionLength(minimum=minimum, maximum=maximum)


def _parse_locus(raw: Any, context: str) -> Locus:
    mapping = as_mapping(raw, context)
    contig = str(require(mapping, "contig", context)).strip()
    if not contig:
        raise ConfigError(f"'{context}.contig' cannot be empty")
    start = as_int(require(mapping, "start", context), f"{context}.start", minimum=1)
    end = as_int(require(mapping, "end", context), f"{context}.end", minimum=1)
    if end < start:
        raise ConfigError(f"'{context}.end' cannot be lower than start")
    return Locus(contig=contig, start=start, end=end)


def _parse_gap_length(raw: Any, context: str, gap_rate: float) -> GapLength:
    if gap_rate == 0:
        return GapLength(minimum=0, maximum=0, mean=0.0)
    mapping = as_mapping(raw, context)
    minimum = as_int(require(mapping, "min", context), f"{context}.min", minimum=1)
    maximum = as_int(require(mapping, "max", context), f"{context}.max", minimum=1)
    mean_value = as_float(
        mapping.get("mean", (minimum + maximum) / 2),
        f"{context}.mean",
        minimum=1.0,
    )
    if minimum > maximum:
        raise ConfigError(f"'{context}.min' cannot be greater than max")
    if not minimum <= mean_value <= maximum:
        raise ConfigError(f"'{context}.mean' must be between min and max")
    return GapLength(minimum=minimum, maximum=maximum, mean=mean_value)


def _parse_group(raw: Any, sequence_type: SequenceType, index: int) -> GroupSpec:
    context = f"groups[{index}]"
    mapping = as_mapping(raw, context)
    group_id = str(require(mapping, "id", context)).strip()
    if not group_id:
        raise ConfigError(f"'{context}.id' cannot be empty")
    if not _GROUP_ID_RE.fullmatch(group_id):
        raise ConfigError(
            f"'{context}.id' may only contain letters, numbers, '.', '_', ':' and '-'"
        )
    count = as_int(require(mapping, "count", context), f"{context}.count", minimum=1)
    identity = as_fraction(require(mapping, "identity", context), f"{context}.identity")
    gap_rate = as_fraction(mapping.get("gap_rate", 0.0), f"{context}.gap_rate")
    deletion_fraction = as_fraction(
        mapping.get("indel_deletion_fraction", 0.5),
        f"{context}.indel_deletion_fraction",
    )
    variable_positions = as_fraction(
        mapping.get("variable_positions", 0.0),
        f"{context}.variable_positions",
    )
    if count == 1 and variable_positions > 0:
        raise ConfigError(
            f"'{context}.variable_positions' must be 0 when count is 1"
        )

    divergence = 1.0 - identity
    if count > 1 and variable_positions > 0:
        minimum_divergence = variable_positions / count
        maximum_divergence = 1.0 - minimum_divergence
        if divergence < minimum_divergence - 1e-12 or divergence > maximum_divergence + 1e-12:
            raise ConfigError(
                f"'{context}' has incompatible identity and variable_positions: "
                f"with {count} sequences, variable_positions must satisfy "
                f"{minimum_divergence:.6f} <= 1 - identity <= {maximum_divergence:.6f}"
            )

    composition = parse_composition(mapping.get("proportion"), sequence_type, context)
    if (identity < 1.0 or variable_positions > 0) and len(composition.symbols) < 2:
        raise ConfigError(
            f"'{context}.proportion' must contain at least two symbols "
            "to introduce substitutions"
        )

    locus = None
    if mapping.get("locus") is not None:
        locus = _parse_locus(mapping["locus"], f"{context}.locus")
        region_len = RegionLength(minimum=locus.length, maximum=locus.length)
    else:
        region_len = _parse_region_length(
            require(mapping, "region_len", context), f"{context}.region_len"
        )

    gap_length = _parse_gap_length(
        mapping.get("gap_length"),
        f"{context}.gap_length",
        gap_rate,
    )

    return GroupSpec(
        group_id=group_id,
        count=count,
        region_len=region_len,
        identity=identity,
        gap_rate=gap_rate,
        indel_deletion_fraction=deletion_fraction,
        gap_length=gap_length,
        variable_positions=variable_positions,
        proportion=composition,
        locus=locus,
    )


def _parse_genome(
    raw: Any, sequence_type: SequenceType, base_dir: Path
) -> GenomeSpec:
    mapping = as_mapping(raw, "genome")
    source = str(mapping.get("source", "")).strip().lower()
    if not source:
        if mapping.get("path") is not None:
            source = "fasta"
        elif mapping.get("sequences") is not None:
            source = "generate"
        else:
            raise ConfigError("'genome' must define 'source', 'path' or 'sequences'")

    if source == "fasta":
        raw_path = mapping.get("path")
        if raw_path is None or not str(raw_path).strip():
            raise ConfigError("'genome.path' is required when source is 'fasta'")
        path = Path(str(raw_path)).expanduser()
        if not path.is_absolute():
            path = base_dir / path
        return GenomeSpec(source="fasta", path=path)

    if source == "generate":
        if mapping.get("path") is not None:
            raise ConfigError("'genome.path' cannot be used when source is 'generate'")
        sequences_raw = as_sequence(
            require(mapping, "sequences", "genome"),
            "genome.sequences",
        )
        if not sequences_raw:
            raise ConfigError("'genome.sequences' must contain at least one sequence group")
        sequences = []
        seen: set[str] = set()
        for index, item in enumerate(sequences_raw):
            spec = parse_sequence_spec(item, sequence_type, index)
            if spec.base_id in seen:
                raise ConfigError(f"Duplicate genome base_id '{spec.base_id}'")
            seen.add(spec.base_id)
            sequences.append(spec)
        return GenomeSpec(source="generate", sequences=tuple(sequences))

    raise ConfigError("'genome.source' must be 'fasta' or 'generate'")


def parse_alignment_config(raw: Any, *, base_dir: Path | None = None) -> AlignmentConfig:
    """Validate a JSON-compatible alignment configuration."""
    mapping = as_mapping(raw, "configuration")
    sequence_type = get_sequence_type(mapping.get("molecule", "dna"))
    seed = parse_seed(mapping.get("seed", False))
    fastq = parse_fastq_settings(mapping.get("fastq"), sequence_type)
    id_padding = as_int(mapping.get("id_padding", 4), "id_padding", minimum=0)
    seq_wrap = parse_seq_wrap(mapping.get("seq_wrap", 70))
    base_directory = base_dir or Path.cwd()

    genome = None
    if mapping.get("genome") is not None:
        genome = _parse_genome(mapping["genome"], sequence_type, base_directory)

    groups_raw = as_sequence(require(mapping, "groups", "configuration"), "groups")
    if not groups_raw:
        raise ConfigError("'groups' must contain at least one group")
    groups = []
    seen: set[str] = set()
    for index, item in enumerate(groups_raw):
        group = _parse_group(item, sequence_type, index)
        if group.group_id in seen:
            raise ConfigError(f"Duplicate group id '{group.group_id}'")
        seen.add(group.group_id)
        groups.append(group)

    return AlignmentConfig(
        sequence_type=sequence_type,
        seed=seed,
        id_padding=id_padding,
        seq_wrap=seq_wrap,
        genome=genome,
        groups=tuple(groups),
        fastq=fastq,
    )
