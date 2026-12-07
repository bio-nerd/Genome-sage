"""Persistent analysis history stored as JSON Lines (one summary per line)."""
from __future__ import annotations

import json
from pathlib import Path

from src.utils.exceptions import HistoryError
from src.utils.logging_utils import get_logger

log = get_logger("history")


class HistoryStore:
    def __init__(self, path: Path):
        self.path = Path(path)

    def append(self, summary: dict) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with self.path.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(summary, sort_keys=True) + "\n")
        except (OSError, TypeError, ValueError) as exc:
            log.error("Could not append to history %s: %s", self.path, exc)
            raise HistoryError(f"Could not write history: {exc}") from exc

    def load(self, limit: int | None = None) -> list[dict]:
        """Return entries newest first. Corrupt lines raise rather than being skipped silently."""
        if not self.path.exists():
            return []
        entries: list[dict] = []
        try:
            with self.path.open(encoding="utf-8") as fh:
                for lineno, line in enumerate(fh, start=1):
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        entries.append(json.loads(line))
                    except json.JSONDecodeError as exc:
                        raise HistoryError(f"Corrupt history line {lineno} in {self.path}: {exc}") from exc
        except OSError as exc:
            raise HistoryError(f"Could not read history: {exc}") from exc
        entries.reverse()
        return entries[:limit] if limit else entries

    def clear(self) -> None:
        try:
            if self.path.exists():
                self.path.unlink()
        except OSError as exc:
            raise HistoryError(f"Could not clear history: {exc}") from exc
