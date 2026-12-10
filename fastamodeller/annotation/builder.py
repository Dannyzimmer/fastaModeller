"""Build annotation features from alignment groups."""

from __future__ import annotations

from ..alignment.models import GroupSpec
from ..alignment.region_selector import GroupRegion
from .models import AnnotationFeature

_FEATURE_TYPES = ("gene", "transcript", "exon")


def build_group_features(
    group: GroupSpec,
    region: GroupRegion,
    *,
    include_sample_metadata: bool = True,
) -> tuple[AnnotationFeature, ...]:
    """Create gene, transcript and exon features for one alignment group."""
    locus = f"{region.contig}:{region.start + 1}-{region.end}"
    start = region.start + 1
    end = region.end
    return tuple(
        AnnotationFeature(
            seqid=region.contig,
            feature_type=feature_type,
            start=start,
            end=end,
            group_id=group.group_id,
            locus=locus,
            n_queries=group.count if include_sample_metadata else None,
            identity_target=group.identity if include_sample_metadata else None,
            gap_rate_target=group.gap_rate if include_sample_metadata else None,
            variable_positions_target=(
                group.variable_positions if include_sample_metadata else None
            ),
        )
        for feature_type in _FEATURE_TYPES
    )


def feature_order(feature: AnnotationFeature) -> int:
    try:
        return _FEATURE_TYPES.index(feature.feature_type)
    except ValueError:
        return len(_FEATURE_TYPES)
