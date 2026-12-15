"""Clinical Research & Biostatistics Toolkit (`clinres_toolkit`)."""

from .biostats import (
    Diagnostic2x2Result,
    MetaAnalysisResult,
    StudyEffect,
    diagnostic_2x2,
    meta_analyze,
    sample_size_two_means,
    sample_size_two_proportions,
    smd_binary,
    smd_continuous,
)

__version__ = "1.0.0"
__all__ = [
    "__version__",
    "Diagnostic2x2Result",
    "MetaAnalysisResult",
    "StudyEffect",
    "diagnostic_2x2",
    "meta_analyze",
    "sample_size_two_means",
    "sample_size_two_proportions",
    "smd_continuous",
    "smd_binary",
]
