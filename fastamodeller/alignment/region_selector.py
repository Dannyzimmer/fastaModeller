"""Select reference loci for alignment groups."""

from __future__ import annotations

import random
from dataclasses import dataclass

from ..errors import ConfigError
from .fasta_catalog import FastaCatalog
from .models import GroupSpec


@dataclass(frozen=True)
class GroupRegion:
    group_id: str
    contig: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start


def select_regions(
    groups: tuple[GroupSpec, ...],
    catalog: FastaCatalog,
    rng: random.Random,
) -> tuple[GroupRegion, ...]:
    regions: list[GroupRegion] = []
    for group in groups:
        if group.locus is not None:
            locus = group.locus
            length = catalog.length(locus.contig)
            start = locus.start - 1
            end = locus.end
            if start < 0 or end > length or end <= start:
                raise ConfigError(
                    f"Locus for group '{group.group_id}' is outside contig "
                    f"'{locus.contig}' (length {length})"
                )
            regions.append(
                GroupRegion(
                    group_id=group.group_id,
                    contig=locus.contig,
                    start=start,
                    end=end,
                )
            )
            continue

        length = rng.randint(group.region_len.minimum, group.region_len.maximum)
        candidates = [
            (contig.name, contig.length)
            for contig in catalog.contigs
            if contig.length >= length
        ]
        if not candidates:
            names = ", ".join(f"{contig.name} ({contig.length})" for contig in catalog.contigs)
            raise ConfigError(
                f"No contig is long enough for group '{group.group_id}' "
                f"(requested length {length}; contigs: {names})"
            )
        weights = [contig_length - length + 1 for _, contig_length in candidates]
        contig_name = rng.choices(
            [name for name, _ in candidates],
            weights=weights,
            k=1,
        )[0]
        contig_length = catalog.length(contig_name)
        start = rng.randint(0, contig_length - length)
        regions.append(
            GroupRegion(
                group_id=group.group_id,
                contig=contig_name,
                start=start,
                end=start + length,
            )
        )
    return tuple(regions)
