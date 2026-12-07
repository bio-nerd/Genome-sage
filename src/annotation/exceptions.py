"""Annotation-specific exceptions."""


class AnnotationError(Exception):
    """Base class for reference annotation failures."""


class AnnotationUnavailableError(AnnotationError):
    """Required annotation data are unavailable."""


class AnnotationFormatError(AnnotationError):
    """An annotation file or record is malformed."""


class AssemblyMismatchError(AnnotationError):
    """Input coordinates and reference annotation use different assemblies."""


class CoordinateMappingError(AnnotationError):
    """An input sequence cannot be mapped using the supplied locus metadata."""
