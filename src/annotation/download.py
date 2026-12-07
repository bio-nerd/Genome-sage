"""Reproducible acquisition of the pinned GENCODE human reference GTF.

Downloads are opt-in and never run during application startup. Files are
written to a temporary path, checked as gzip, hashed, and atomically moved
into the release-specific reference directory. A local manifest records the
source and observed SHA-256 digest.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
from pathlib import Path
import tempfile
from urllib.error import URLError
from urllib.request import Request, urlopen

from .exceptions import AnnotationError, AnnotationFormatError
from .models import AnnotationProvenance


GENCODE_PROVIDER = "GENCODE"
GENCODE_HUMAN_RELEASE = "50"
GENCODE_ASSEMBLY = "GRCh38"
GENCODE_FILENAME = "gencode.v50.annotation.gtf.gz"
GENCODE_SOURCE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
    "release_50/gencode.v50.annotation.gtf.gz"
)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validate_gzip(path: Path) -> None:
    """Read the complete compressed stream so truncation/CRC errors surface."""
    try:
        with gzip.open(path, "rb") as handle:
            while handle.read(1024 * 1024):
                pass
    except (OSError, EOFError) as exc:
        raise AnnotationFormatError(
            f"Downloaded annotation is not a valid gzip stream: {exc}"
        ) from exc


def download_gencode_human(
    data_root: str | Path,
    *,
    expected_sha256: str | None = None,
    timeout: float = 60.0,
    chunk_size: int = 1024 * 1024,
) -> AnnotationProvenance:
    """Download pinned GENCODE v50 comprehensive CHR GTF.

    Args:
        data_root: Root directory for reference datasets.
        expected_sha256: Optional independently obtained SHA-256 digest. When
            supplied, the download is rejected unless it matches exactly.
        timeout: Network timeout in seconds.
        chunk_size: Streaming download chunk size.

    Returns:
        Provenance for the verified local GTF.
    """
    if timeout <= 0:
        raise ValueError("timeout must be positive")
    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive")
    if expected_sha256 is not None:
        expected_sha256 = expected_sha256.lower()
        if (
            len(expected_sha256) != 64
            or any(c not in "0123456789abcdef" for c in expected_sha256)
        ):
            raise ValueError("expected_sha256 must be 64 hexadecimal characters")

    target_dir = (
        Path(data_root)
        / "reference"
        / "gencode"
        / GENCODE_ASSEMBLY
        / f"release_{GENCODE_HUMAN_RELEASE}"
    )
    target = target_dir / GENCODE_FILENAME
    manifest_path = target_dir / "manifest.json"
    target_dir.mkdir(parents=True, exist_ok=True)

    fd, temporary_name = tempfile.mkstemp(
        prefix=f".{GENCODE_FILENAME}.", suffix=".part", dir=target_dir
    )
    os.close(fd)
    temporary = Path(temporary_name)

    try:
        request = Request(
            GENCODE_SOURCE_URL,
            headers={"User-Agent": "GENOME-SAGE/Phase2 reference-data downloader"},
        )
        try:
            with urlopen(request, timeout=timeout) as response, temporary.open("wb") as output:
                while True:
                    chunk = response.read(chunk_size)
                    if not chunk:
                        break
                    output.write(chunk)
                output.flush()
                os.fsync(output.fileno())
        except (OSError, URLError) as exc:
            raise AnnotationError(
                f"Could not download GENCODE release {GENCODE_HUMAN_RELEASE}: {exc}"
            ) from exc

        if temporary.stat().st_size == 0:
            raise AnnotationFormatError("Downloaded GENCODE file is empty")

        _validate_gzip(temporary)
        observed_sha256 = _sha256_file(temporary)
        if expected_sha256 is not None and observed_sha256 != expected_sha256:
            raise AnnotationError(
                "GENCODE SHA-256 mismatch: "
                f"expected {expected_sha256}, observed {observed_sha256}"
            )

        os.replace(temporary, target)
        manifest = {
            "provider": GENCODE_PROVIDER,
            "organism": "Homo sapiens",
            "release": GENCODE_HUMAN_RELEASE,
            "assembly": GENCODE_ASSEMBLY,
            "assembly_patch": "GRCh38.p14",
            "annotation_scope": "comprehensive",
            "regions": "CHR",
            "source_url": GENCODE_SOURCE_URL,
            "filename": GENCODE_FILENAME,
            "sha256": observed_sha256,
            "coordinate_system_in_source": "1-based-inclusive GTF",
            "downloaded_file_validated_as_gzip": True,
        }
        manifest_temp = manifest_path.with_suffix(".json.tmp")
        manifest_temp.write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
        os.replace(manifest_temp, manifest_path)

        return AnnotationProvenance(
            provider=GENCODE_PROVIDER,
            release=GENCODE_HUMAN_RELEASE,
            assembly=GENCODE_ASSEMBLY,
            source_url=GENCODE_SOURCE_URL,
            filename=GENCODE_FILENAME,
            sha256=observed_sha256,
        )
    except AnnotationError:
        raise
    except OSError as exc:
        raise AnnotationError(
            f"Could not store GENCODE reference data: {exc}"
        ) from exc
    finally:
        try:
            temporary.unlink(missing_ok=True)
        except OSError:
            pass
