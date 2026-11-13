"""fastaModeller: random FASTA sequence generation from JSON configuration."""

__version__ = "1.0.0"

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
from .generation import (  # noqa: E402
    GenerationService,
    generate_to_files,
    resolve_seed,
)
from .reporting import format_report  # noqa: E402

__all__ = [
    "__version__",
    "Composition",
    "Config",
    "ConfigError",
    "ConfigLoader",
    "FastaModellerError",
    "GenerationError",
    "GenerationService",
    "Insert",
    "OutputError",
    "Repeat",
    "SequenceSpec",
    "SequenceType",
    "format_report",
    "generate_to_files",
    "get_sequence_type",
    "resolve_seed",
]
