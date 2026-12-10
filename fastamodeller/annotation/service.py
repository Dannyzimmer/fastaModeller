"""Reference-only GFF3/GTF annotation generation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..alignment.fasta_catalog import FastaCatalog
from ..alignment.models import AlignmentConfig
from ..alignment.region_selector import select_regions
from ..errors import ConfigError
from ..generation.rng import batch_rng, resolve_seed
from .builder import build_group_features
from .gff3 import write_gff3
from .gtf import write_gtf
from .models import AnnotationFeature


@dataclass(frozen=True)
class AnnotationResult:
    seed: int
    gff_path: Path | None
    gtf_path: Path | None
    group_count: int


class AnnotationService:
    """Resolve alignment loci and write reference annotations only."""

    def __init__(
        self,
        config: AlignmentConfig,
        genome_path: Path,
        seed: int | None = None,
    ) -> None:
        self.config = config
        self.genome_path = Path(genome_path)
        self.seed = resolve_seed(seed, config.seed)

    def annotate(
        self,
        *,
        gff_output: Path | None = None,
        gtf_output: Path | None = None,
    ) -> AnnotationResult:
        if gff_output is None and gtf_output is None:
            raise ConfigError("At least one of gff_output or gtf_output is required")
        if gff_output is not None and gtf_output is not None and gff_output == gtf_output:
            raise ConfigError("GFF3 and GTF outputs must be different files")
        for path, label in ((gff_output, "GFF3"), (gtf_output, "GTF")):
            if path is not None and path == self.genome_path:
                raise ConfigError(f"{label} output cannot overwrite the genome input")

        catalog = FastaCatalog.scan(self.genome_path)
        regions = select_regions(
            self.config.groups,
            catalog,
            batch_rng(self.seed, "alignment-regions"),
        )
        features: list[AnnotationFeature] = []
        for group, region in zip(self.config.groups, regions, strict=True):
            features.extend(
                build_group_features(
                    group,
                    region,
                    include_sample_metadata=False,
                )
            )

        if gff_output is not None:
            write_gff3(gff_output, features, catalog)
        if gtf_output is not None:
            write_gtf(gtf_output, features, catalog)
        return AnnotationResult(
            seed=self.seed,
            gff_path=gff_output,
            gtf_path=gtf_output,
            group_count=len(self.config.groups),
        )
