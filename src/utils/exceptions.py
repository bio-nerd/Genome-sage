"""Project-specific exceptions so callers can handle failures precisely."""


class GenomeSageError(Exception):
    """Base class for all GENOME-SAGE errors."""


class SequenceValidationError(GenomeSageError):
    """The supplied sequence is not valid DNA under the chosen policy."""


class FastaParseError(GenomeSageError):
    """The supplied FASTA content is malformed."""


class ReportError(GenomeSageError):
    """A report could not be generated or exported."""


class HistoryError(GenomeSageError):
    """The analysis history store could not be read or written."""
