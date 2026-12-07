"""Strict, streaming parser for GENCODE-compatible GTF files."""
from __future__ import annotations

from dataclasses import dataclass
import gzip
from pathlib import Path
import re
from typing import Iterable, TextIO

from .coordinates import gtf_to_interval
from .models import GenomicInterval


_ATTRIBUTE_PATTERN = re.compile(r'\s*([^\s;]+)\s+"((?:\\\\.|[^"\\\\])*)"\s*;?')


@dataclass(frozen=True)
class GTFRecord:
    """One GTF row, retaining source coordinates and ordered attributes."""

    seqname: str
    source: str
    feature: str
    start: int
    end: int
    score: str
    strand: str
    frame: str
    attributes: tuple[tuple[str, str], ...]
    line_number: int

    @property
    def interval(self) -> GenomicInterval:
        """Return the feature interval in internal 0-based half-open form."""
        return gtf_to_interval(self.seqname, self.start, self.end, self.strand)

    def get(self, key: str, default: str | None = None) -> str | None:
        """Return the first value for an attribute, preserving duplicate tags."""
        for attr_key, value in self.attributes:
            if attr_key == key:
                return value
        return default

    def get_all(self, key: str) -> tuple[str, ...]:
        """Return every value for a possibly repeated attribute."""
        return tuple(value for attr_key, value in self.attributes if attr_key == key)


def parse_gtf_attributes(text: str) -> tuple[tuple[str, str], ...]:
    """Parse GTF key-quoted-value attributes without losing duplicate keys."""
    attributes: list[tuple[str, str]] = []
    position = 0
    while position < len(text):
        while position < len(text) and text[position].isspace():
            position += 1
        if position == len(text):
            break
        match = _ATTRIBUTE_PATTERN.match(text, position)
        if match is None:
            raise ValueError(f"malformed GTF attribute near {text[position:position + 40]!r}")
        key, value = match.groups()
        value = value.replace(r'\"', '"').replace(r"\\\\", "\\\\")
        attributes.append((key, value))
        position = match.end()
    return tuple(attributes)


def iter_gtf_records(lines: Iterable[str]) -> Iterable[GTFRecord]:
    """Yield validated GTF records from text lines, with line-aware errors."""
    for line_number, raw_line in enumerate(lines, start=1):
        line = raw_line.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        columns = line.split("\t")
        if len(columns) != 9:
            raise ValueError(
                f"GTF line {line_number}: expected 9 tab-separated columns, got {len(columns)}"
            )
        seqname, source, feature, start_text, end_text, score, strand, frame, attr_text = columns
        try:
            start = int(start_text)
            end = int(end_text)
        except ValueError as exc:
            raise ValueError(f"GTF line {line_number}: start/end must be integers") from exc
        if start < 1 or end < start:
            raise ValueError(
                f"GTF line {line_number}: coordinates must satisfy 1 <= start <= end"
            )
        if strand not in {"+", "-", "."}:
            raise ValueError(f"GTF line {line_number}: invalid strand {strand!r}")
        if frame not in {".", "0", "1", "2"}:
            raise ValueError(f"GTF line {line_number}: invalid frame {frame!r}")
        if not seqname or not source or not feature:
            raise ValueError(f"GTF line {line_number}: seqname, source and feature are required")
        try:
            attributes = parse_gtf_attributes(attr_text)
        except ValueError as exc:
            raise ValueError(f"GTF line {line_number}: {exc}") from exc
        yield GTFRecord(
            seqname=seqname,
            source=source,
            feature=feature,
            start=start,
            end=end,
            score=score,
            strand=strand,
            frame=frame,
            attributes=attributes,
            line_number=line_number,
        )


def parse_gtf(path: str | Path) -> Iterable[GTFRecord]:
    """Stream records from a plain-text or gzip-compressed GTF file."""
    source = Path(path)
    opener = gzip.open if source.suffix.lower() == ".gz" else open
    try:
        with opener(source, "rt", encoding="utf-8", newline="") as handle:
            yield from iter_gtf_records(handle)
    except (OSError, EOFError) as exc:
        raise ValueError(f"could not read GTF file {source}: {exc}") from exc
