"""Read-only model registry (``models/registry.json``).

A model is listed only if it has an entry with real evaluation metrics. With no registry
file (the Phase 1 state) the registry is empty and consumers must show "unavailable".
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from src.utils.exceptions import GenomeSageError

REQUIRED_KEYS = ("name", "version", "task", "checkpoint", "dataset", "metrics")


class RegistryError(GenomeSageError):
    pass


@dataclass(frozen=True)
class ModelCard:
    name: str
    version: str
    task: str
    checkpoint: str
    dataset: dict
    metrics: dict
    status: str = "experimental"
    notes: str = ""


def load_registry(models_dir: Path) -> list[ModelCard]:
    path = Path(models_dir) / "registry.json"
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise RegistryError(f"Cannot read model registry {path}: {exc}") from exc
    if not isinstance(data, list):
        raise RegistryError("registry.json must contain a JSON list of model entries.")
    cards = []
    for i, entry in enumerate(data):
        missing = [k for k in REQUIRED_KEYS if k not in entry]
        if missing:
            raise RegistryError(f"Registry entry {i} is missing required keys: {missing}")
        cards.append(ModelCard(**{k: entry[k] for k in ModelCard.__dataclass_fields__ if k in entry}))
    return cards
