import gzip
import hashlib
import json

import pytest

from src.annotation import download as download_module
from src.annotation.download import download_gencode_human
from src.annotation.exceptions import AnnotationError, AnnotationFormatError


class FakeResponse:
    def __init__(self, payload):
        self.payload = payload
        self.offset = 0

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def read(self, size=-1):
        if self.offset >= len(self.payload):
            return b""
        if size < 0:
            size = len(self.payload)
        chunk = self.payload[self.offset:self.offset + size]
        self.offset += len(chunk)
        return chunk


def _gzip_payload():
    import io
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode="wb") as handle:
        handle.write(
            b'##gtf-version 2.2\n'
            b'chr1\ttest\tgene\t1\t10\t.\t+\t.\tgene_id "GENE1";\n'
        )
    return buffer.getvalue()


def test_download_streams_validates_hash_and_writes_manifest(tmp_path, monkeypatch):
    payload = _gzip_payload()
    monkeypatch.setattr(
        download_module, "urlopen", lambda *a, **k: FakeResponse(payload)
    )

    provenance = download_gencode_human(
        tmp_path, expected_sha256=hashlib.sha256(payload).hexdigest(), chunk_size=7
    )

    target = (
        tmp_path / "reference" / "gencode" / "GRCh38" / "release_50"
        / "gencode.v50.annotation.gtf.gz"
    )
    manifest = json.loads((target.parent / "manifest.json").read_text())
    assert target.read_bytes() == payload
    assert provenance.sha256 == hashlib.sha256(payload).hexdigest()
    assert manifest["release"] == "50"
    assert manifest["regions"] == "CHR"
    assert manifest["sha256"] == provenance.sha256


def test_download_rejects_checksum_mismatch_without_publishing_file(tmp_path, monkeypatch):
    payload = _gzip_payload()
    monkeypatch.setattr(
        download_module, "urlopen", lambda *a, **k: FakeResponse(payload)
    )

    with pytest.raises(AnnotationError, match="SHA-256 mismatch"):
        download_gencode_human(tmp_path, expected_sha256="0" * 64)

    release_dir = tmp_path / "reference" / "gencode" / "GRCh38" / "release_50"
    assert not (release_dir / "gencode.v50.annotation.gtf.gz").exists()
    assert not (release_dir / "manifest.json").exists()


def test_download_rejects_corrupt_gzip(tmp_path, monkeypatch):
    monkeypatch.setattr(
        download_module, "urlopen", lambda *a, **k: FakeResponse(b"not gzip")
    )
    with pytest.raises(AnnotationFormatError):
        download_gencode_human(tmp_path)


def test_download_rejects_empty_payload(tmp_path, monkeypatch):
    monkeypatch.setattr(
        download_module, "urlopen", lambda *a, **k: FakeResponse(b"")
    )
    with pytest.raises(AnnotationFormatError, match="empty"):
        download_gencode_human(tmp_path)


def test_download_removes_partial_file_after_failure(tmp_path, monkeypatch):
    class BrokenResponse(FakeResponse):
        def read(self, size=-1):
            if self.offset:
                raise OSError("connection interrupted")
            self.offset = 1
            return b"partial"

    monkeypatch.setattr(
        download_module, "urlopen", lambda *a, **k: BrokenResponse(b"")
    )
    with pytest.raises(AnnotationError):
        download_gencode_human(tmp_path)

    release_dir = tmp_path / "reference" / "gencode" / "GRCh38" / "release_50"
    assert list(release_dir.glob("*.part")) == []
