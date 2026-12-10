"""fastaModeller: random FASTA sequence generation from JSON configuration."""

__version__ = "1.7.0"

from .alignment import (  # noqa: E402
    AlignmentConfig,
    AlignmentConfigLoader,
    AlignmentResult,
    AlignmentService,
    generate_alignments,
)
from .annotation.service import AnnotationResult, AnnotationService  # noqa: E402
from .config import (  # noqa: E402
    Composition,
    Config,
    ConfigLoader,
    Insert,
    Repeat,
    SequenceSpec,
    SequenceType,
    get_sequence_type,
)
from .errors import (  # noqa: E402
    ConfigError,
    FastaModellerError,
    GenerationError,
    OutputError,
)
from .fastq.models import FastqRecord, FastqSettings  # noqa: E402
from .generation import (  # noqa: E402
    GenerationService,
    generate_to_files,
    resolve_seed,
)
from .reporting import format_report  # noqa: E402

__all__ = [
    "__version__",
    "AlignmentConfig",
    "AlignmentConfigLoader",
    "AlignmentResult",
    "AlignmentService",
    "AnnotationResult",
    "AnnotationService",
    "Composition",
    "Config",
    "ConfigError",
    "ConfigLoader",
    "FastaModellerError",
    "FastqRecord",
    "FastqSettings",
    "GenerationError",
    "GenerationService",
    "Insert",
    "OutputError",
    "Repeat",
    "SequenceSpec",
    "SequenceType",
    "format_report",
    "generate_alignments",
    "generate_to_files",
    "get_sequence_type",
    "resolve_seed",
]
