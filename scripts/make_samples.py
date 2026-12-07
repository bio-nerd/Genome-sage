"""Generate deterministic SYNTHETIC test sequences (NOT biological data).

Run from the repository root:  python scripts/make_samples.py
Outputs data/samples/synthetic_samples.fasta and data/samples/invalid_example.fasta.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.preprocessing.fasta import format_fasta  # noqa: E402
from src.preprocessing.features import reverse_complement  # noqa: E402
from src.preprocessing.orf import STANDARD_CODE  # noqa: E402

SEED = 20240607
rng = random.Random(SEED)
SENSE_CODONS = [c for c, aa in STANDARD_CODE.items() if aa != "*" and c != "ATG"]


def random_dna(n: int, gc: float = 0.5) -> str:
    return "".join(rng.choices("ACGT", weights=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2], k=n))


def planted_orf(codons: int) -> str:
    return "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(codons - 1)) + "TAA"


def main() -> None:
    out = Path(__file__).resolve().parent.parent / "data" / "samples"
    out.mkdir(parents=True, exist_ok=True)

    plus = random_dna(200) + planted_orf(120) + random_dna(340)
    minus = random_dna(300) + reverse_complement(planted_orf(100)) + random_dna(300)
    shift = random_dna(1000, 0.35) + random_dna(1000, 0.65)
    amb = list(random_dna(600))
    amb[100:125] = "N" * 25
    for pos, code in ((200, "R"), (210, "Y"), (330, "K")):
        amb[pos] = code
    amb[400:440] = [c.lower() for c in amb[400:440]]
    cpg = "".join(rng.choices("ACGT", weights=[0.15, 0.35, 0.35, 0.15], k=800))

    records = [
        ("synthetic_plus_orf", "synthetic: planted 120-aa forward ORF starting at 201 (an upstream in-frame ATG in the random flank can extend the reported ORF)", plus),
        ("synthetic_minus_orf", "synthetic: planted 100-aa ORF on the reverse strand at 301-603", minus),
        ("synthetic_gc_shift", "synthetic: first 1000 nt ~35% GC, last 1000 nt ~65% GC", shift),
        ("synthetic_ambiguous", "synthetic: N run, IUPAC codes and a soft-masked (lower-case) stretch", "".join(amb)),
        ("synthetic_cpg_rich", "synthetic: GC-rich composition", cpg),
    ]
    (out / "synthetic_samples.fasta").write_text(format_fasta([(f"{i} {d}", s) for i, d, s in records]),
                                                 encoding="utf-8")
    (out / "invalid_example.fasta").write_text(
        ">invalid_example contains characters outside the DNA alphabet\nATGCCCGATXXTAGC12ATGC\n", encoding="utf-8")
    print(f"Wrote {len(records)} synthetic records and an invalid example to {out}")


if __name__ == "__main__":
    main()
