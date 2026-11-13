"""Application error hierarchy."""


class FastaModellerError(Exception):
    """Base class for all application errors."""


class ConfigError(FastaModellerError):
    """The configuration is missing, malformed or inconsistent."""


class GenerationError(FastaModellerError):
    """Generation could not be completed with the requested configuration."""


class OutputError(FastaModellerError):
    """An output file could not be written."""
