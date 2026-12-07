"""Strict, dependency-free FASTA parsing and writing."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from src.utils.exceptions import FastaParseError
from src.utils.logging_utils import get_logger

log = get_logger("fasta")


@dataclass(frozen=True)
class FastaRecord:
    id: str
    description: str
    sequence: str  # raw (un-normalised) concatenated sequence lines

    @property
    def header(self) -> str:
        return f"{self.id} {self.description}".strip()


def parse_fasta(text: str) -> list[FastaRecord]:
    """Parse FASTA text into records.

    Rules (all violations raise :class:`FastaParseError`):
      * the first non-blank line must be a header starting with ``>``;
      * every header must have a non-empty identifier;
      * every record must contain at least one sequence character;
      * identifiers must be unique.
    Blank lines and Windows/Mac line endings are tolerated. Lines starting with ``;``
    (legacy comments) are ignored.
    """
    if text is None or not text.strip():
        raise FastaParseError("FASTA input is empty.")

    records: list[FastaRecord] = []
    seen: set[str] = set()
    header: str | None = None
    header_line = 0
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        parts = header.split(None, 1)
        if not parts:
            raise FastaParseError(f"Line {header_line}: header has no identifier.")
        rec_id = parts[0]
        desc = parts[1] if len(parts) > 1 else ""
        seq = "".join(chunks)
        if not seq.strip():
            raise FastaParseError(f"Record {rec_id!r} (line {header_line}) has no sequence.")
        if rec_id in seen:
            raise FastaParseError(f"Duplicate record identifier {rec_id!r} (line {header_line}).")
        seen.add(rec_id)
        records.append(FastaRecord(rec_id, desc, seq))

    for lineno, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            header_line = lineno
            chunks = []
        else:
            if header is None:
                raise FastaParseError(f"Line {lineno}: sequence data found before the first '>' header.")
            chunks.append(line)
    flush()
    log.debug("Parsed %d FASTA record(s)", len(records))
    return records


def parse_fasta_bytes(data: bytes) -> list[FastaRecord]:
    """Parse uploaded bytes; UTF-8 (with optional BOM) is required."""
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise FastaParseError(f"FASTA file is not valid UTF-8 text: {exc}") from exc
    return parse_fasta(text)


def parse_fasta_file(path: str | Path) -> list[FastaRecord]:
    p = Path(path)
    try:
        return parse_fasta_bytes(p.read_bytes())
    except OSError as exc:
        raise FastaParseError(f"Cannot read FASTA file {p}: {exc}") from exc


def format_fasta(records: list[FastaRecord] | list[tuple[str, str]], width: int = 70) -> str:
    """Serialise records (FastaRecord or (header, sequence) tuples) to FASTA text."""
    if width <= 0:
        raise ValueError("width must be positive")
    out: list[str] = []
    for rec in records:
        header, seq = (rec.header, rec.sequence) if isinstance(rec, FastaRecord) else rec
        out.append(f">{header}")
        out.extend(seq[i:i + width] for i in range(0, len(seq), width))
    return "\n".join(out) + "\n"
