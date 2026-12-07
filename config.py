"""Central configuration for GENOME-SAGE.

Values come from environment variables (see ``.env.example``) with safe defaults.
No third-party configuration library is used on purpose.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

from src import __version__

BASE_DIR = Path(__file__).resolve().parent

APP_NAME = "GENOME-SAGE"
APP_VERSION = __version__

# Organisms and assemblies the platform *accepts as metadata*. In Phase 1 no
# reference-dependent analysis exists, so the selection is only recorded in
# reports. Adding an organism later means adding an entry here plus its data.
SUPPORTED_ORGANISMS: dict[str, list[str]] = {
    "Homo sapiens": ["GRCh38"],
}

# Honest, explicit implementation status of every module. Update this registry
# only when a module is genuinely implemented and tested.
MODULE_STATUS: dict[str, dict[str, str]] = {
    "Sequence Intelligence": {
        "status": "implemented",
        "phase": "1",
        "notes": "Validation, FASTA, composition, k-mers, GC skew, six-frame ORFs, quality metrics.",
    },
    "Gene Intelligence": {"status": "not implemented", "phase": "2", "notes": "Requires GENCODE integration."},
    "Regulatory Intelligence": {"status": "not implemented", "phase": "3", "notes": "Requires ENCODE and JASPAR."},
    "Splicing Intelligence": {"status": "not implemented", "phase": "4", "notes": "Requires trained splice models."},
    "Variant Intelligence": {"status": "not implemented", "phase": "5", "notes": "Requires ClinVar / gnomAD."},
    "Biological Interpretation Engine": {"status": "not implemented", "phase": "6", "notes": "Requires modules 2-5."},
}

DISCLAIMER = (
    "GENOME-SAGE output consists of computational analyses of the supplied sequence. "
    "It is intended for research use only and is not a medical diagnosis. Open reading "
    "frames are sequence-level candidates; they are not evidence that a gene is expressed "
    "or functional."
)


def _env_int(name: str, default: int) -> int:
    raw = os.environ.get(name)
    if raw is None or raw.strip() == "":
        return default
    try:
        value = int(raw)
    except ValueError as exc:
        raise ValueError(f"Environment variable {name} must be an integer, got {raw!r}") from exc
    if value <= 0:
        raise ValueError(f"Environment variable {name} must be positive, got {value}")
    return value


@dataclass(frozen=True)
class Settings:
    log_level: str = field(default_factory=lambda: os.environ.get("GENOME_SAGE_LOG_LEVEL", "INFO").upper())
    max_sequence_length: int = field(default_factory=lambda: _env_int("GENOME_SAGE_MAX_SEQUENCE_LENGTH", 5_000_000))
    data_dir: Path = field(default_factory=lambda: Path(os.environ.get("GENOME_SAGE_DATA_DIR", BASE_DIR / "data")))
    models_dir: Path = field(default_factory=lambda: Path(os.environ.get("GENOME_SAGE_MODELS_DIR", BASE_DIR / "models")))
    reports_dir: Path = field(default_factory=lambda: Path(os.environ.get("GENOME_SAGE_REPORTS_DIR", BASE_DIR / "reports")))

    # Quality-flag thresholds (documented in docs/SCIENTIFIC_ASSUMPTIONS.md).
    max_ambiguous_fraction_warn: float = 0.05
    homopolymer_warn_length: int = 10
    low_complexity_entropy_bits: float = 1.5  # max possible for DNA is 2.0


def get_settings() -> Settings:
    return Settings()
