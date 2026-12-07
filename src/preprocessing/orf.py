"""Open reading frame (ORF) detection across all six reading frames.

Definition used (documented in docs/SCIENTIFIC_ASSUMPTIONS.md):
  * Translation table is explicit (``table=``). The default is NCBI table 1, the standard code,
    which is the code of the human *nuclear* genome. NCBI table 2 (vertebrate mitochondrial,
    i.e. human mtDNA) and table 11 (bacterial/archaeal/plastid) are also available.
  * Initiation. The default start codon is ATG only. Other start codons may be requested, but only
    those that NCBI lists as initiation codons for the selected table (table 1: ATG, CTG, TTG;
    table 2: ATG, ATA, ATT, ATC, GTG; table 11: ATG, GTG, TTG, CTG, ATT, ATC, ATA). Requesting
    e.g. GTG under table 1 is an error, not a silent acceptance. An initiation codon is decoded
    by the initiator Met-tRNA, so the first residue of every ORF protein is Met ('M') whatever
    the start codon is; internal codons use the table's normal translation.
  * Termination. Stop codons are those of the selected table (table 1: TAA, TAG, TGA;
    table 2: TAA, TAG, AGA, AGG). Stop-codon readthrough and selenocysteine/pyrrolysine
    recoding are not modelled: such codons are stops.
  * An ORF begins at the first in-frame start codon after the previous in-frame stop
    (or sequence start) and ends at the next in-frame stop codon, inclusive of the stop.
    Consequently nested ORFs sharing a stop codon are reported once, as the longest one.
  * Codons containing ambiguity codes are translated as 'X' and can never act as start or
    stop codons.
  * Frames: +1,+2,+3 start at offsets 0,1,2 of the supplied strand; -1,-2,-3 start at
    offsets 0,1,2 of the reverse complement (so -1 begins at the last nucleotide).
  * Reported coordinates are always on the forward strand, 0-based half-open.
ORFs are *candidates* only; they are not gene predictions.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass

from src.preprocessing.features import reverse_complement

_BASES = "TCAG"
_STANDARD_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_STANDARD_MAP: dict[str, str] = {
    a + b + c: _STANDARD_AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)
}
STANDARD_CODE: dict[str, str] = dict(_STANDARD_MAP)  # NCBI table 1 (kept for backward compatibility)
STOP_CODONS = frozenset(c for c, aa in STANDARD_CODE.items() if aa == "*")
FRAME_LABELS = ("+1", "+2", "+3", "-1", "-2", "-3")

DEFAULT_TABLE = 1  # standard code = human nuclear genome


@dataclass(frozen=True)
class GeneticCode:
    """A genetic code with its initiation policy.

    ``allowed_start_codons`` are the initiation codons NCBI lists for the table;
    ``default_start_codons`` is what is used when the caller does not choose (ATG only).
    """

    table_id: int
    name: str
    codon_to_aa: dict
    stop_codons: frozenset
    default_start_codons: tuple
    allowed_start_codons: tuple


def _make_code(table_id: int, name: str, changes: dict[str, str], starts: tuple[str, ...]) -> GeneticCode:
    cmap = {**_STANDARD_MAP, **changes}
    return GeneticCode(
        table_id=table_id, name=name, codon_to_aa=cmap,
        stop_codons=frozenset(c for c, aa in cmap.items() if aa == "*"),
        default_start_codons=("ATG",), allowed_start_codons=tuple(sorted(starts)),
    )


# Sources: NCBI Genetic Codes (gc.prt). Only differences from table 1 are listed.
GENETIC_CODES: dict[int, GeneticCode] = {
    1: _make_code(1, "Standard (human nuclear)", {}, ("ATG", "CTG", "TTG")),
    2: _make_code(2, "Vertebrate mitochondrial (human mtDNA)",
                  {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"}, ("ATT", "ATC", "ATA", "ATG", "GTG")),
    11: _make_code(11, "Bacterial, archaeal and plant plastid", {},
                   ("TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG")),
}


def get_genetic_code(table: int | GeneticCode = DEFAULT_TABLE) -> GeneticCode:
    if isinstance(table, GeneticCode):
        return table
    if isinstance(table, bool) or not isinstance(table, int) or table not in GENETIC_CODES:
        raise ValueError(f"Unsupported translation table {table!r}; supported: {sorted(GENETIC_CODES)}")
    return GENETIC_CODES[table]


def translate(seq: str, stop_symbol: str = "*", table: int | GeneticCode = DEFAULT_TABLE,
              initiator_met: bool = False) -> str:
    """Translate from position 0 with the selected table; a trailing partial codon is ignored.

    With ``initiator_met=True`` the first codon is translated as Met, as for an initiation codon
    (used for ORF proteins, whose first codon is always a start codon).
    """
    code = get_genetic_code(table).codon_to_aa
    out = []
    for i in range(0, len(seq) - 2, 3):
        aa = "M" if (initiator_met and i == 0) else code.get(seq[i:i + 3], "X")
        out.append(stop_symbol if aa == "*" else aa)
    return "".join(out)


@dataclass(frozen=True)
class ORF:
    orf_id: str
    strand: str          # '+' or '-'
    frame: str           # '+1'..'-3'
    start: int           # 0-based, forward strand
    end: int             # exclusive, forward strand
    length_nt: int
    length_aa: int       # excludes the stop codon
    start_codon: str
    stop_codon: str | None
    complete: bool       # True if terminated by an in-frame stop codon
    protein: str
    translation_table: int = DEFAULT_TABLE

    def to_dict(self, include_protein: bool = True) -> dict:
        d = asdict(self)
        d["start_1based"], d["end_1based"] = self.start + 1, self.end
        if not include_protein:
            d.pop("protein")
        return d


def _scan(strand_seq: str, starts: frozenset[str], stops: frozenset[str], min_aa: int, include_partial: bool):
    n = len(strand_seq)
    for offset in range(3):
        start = None
        last_end = offset + 3 * ((n - offset) // 3)
        for i in range(offset, n - 2, 3):
            codon = strand_seq[i:i + 3]
            if start is None and codon in starts:
                start = i
            if codon in stops:
                if start is not None and (i - start) // 3 >= min_aa:
                    yield offset, start, i + 3, True
                start = None
        if start is not None and include_partial and (last_end - start) // 3 >= min_aa:
            yield offset, start, last_end, False


def find_orfs(
    seq: str,
    *,
    min_protein_length_aa: int = 30,
    start_codons: tuple[str, ...] | None = None,
    include_partial: bool = False,
    strands: tuple[str, ...] = ("+", "-"),
    table: int | GeneticCode = DEFAULT_TABLE,
) -> list[ORF]:
    """Find ORFs on the requested strands using translation table ``table`` (default: 1, standard).

    ``start_codons=None`` means the table's default (ATG). Explicit start codons must be
    initiation codons of the selected table; anything else raises ``ValueError``.
    ``include_partial`` adds ORFs that have a start codon but run off the 3' end of the
    sequence without a stop (flagged ``complete=False``). ORFs lacking a start codon at the
    5' edge are never reported. Results are sorted by start, end, strand and numbered.
    """
    code = get_genetic_code(table)
    if start_codons is None:
        start_codons = code.default_start_codons
    if min_protein_length_aa < 1:
        raise ValueError("min_protein_length_aa must be >= 1")
    if not start_codons or any(len(c) != 3 or set(c) - set("ACGT") for c in start_codons):
        raise ValueError(f"start_codons must be 3-letter A/C/G/T strings, got {start_codons!r}")
    not_allowed = sorted(set(start_codons) - set(code.allowed_start_codons))
    if not_allowed:
        raise ValueError(
            f"{', '.join(not_allowed)} is not an initiation codon in translation table {code.table_id} "
            f"({code.name}); allowed: {', '.join(code.allowed_start_codons)}. "
            "Choose a different table if a different initiation set is intended."
        )
    if not strands or set(strands) - {"+", "-"}:
        raise ValueError("strands must be a non-empty subset of ('+', '-')")
    if set(seq) - set("ACGTRYSWKMBDHVN"):
        raise ValueError("find_orfs expects upper-case IUPAC DNA; run preprocess_sequence first")

    starts = frozenset(start_codons)
    length = len(seq)
    raw: list[tuple] = []
    for strand in strands:
        s = seq if strand == "+" else reverse_complement(seq)
        for offset, a, b, complete in _scan(s, starts, code.stop_codons, min_protein_length_aa, include_partial):
            body_end = b - 3 if complete else b
            if strand == "+":
                f_start, f_end, frame = a, b, FRAME_LABELS[offset]
            else:
                f_start, f_end, frame = length - b, length - a, FRAME_LABELS[3 + offset]
            raw.append((f_start, f_end, strand, frame, s[a:a + 3], s[b - 3:b] if complete else None,
                        complete, translate(s[a:body_end], table=code, initiator_met=True)))
    raw.sort(key=lambda r: (r[0], r[1], r[2]))
    return [
        ORF(f"ORF_{i:04d}", strand, frame, fs, fe, fe - fs, len(protein), sc, stc, complete, protein,
            code.table_id)
        for i, (fs, fe, strand, frame, sc, stc, complete, protein) in enumerate(raw, start=1)
    ]


def six_frame_summary(orfs: list[ORF]) -> dict[str, dict]:
    """Per-frame ORF count and longest ORF (aa) for all six frames (zeros when absent)."""
    counts = Counter(o.frame for o in orfs)
    return {
        f: {"count": counts.get(f, 0),
            "longest_aa": max((o.length_aa for o in orfs if o.frame == f), default=0)}
        for f in FRAME_LABELS
    }
