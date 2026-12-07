"""Sequence composition features: nucleotide counts, GC/AT content, GC skew, k-mers, quality.

Scientific conventions (see docs/SCIENTIFIC_ASSUMPTIONS.md):
  * GC/AT content and GC skew are computed over unambiguous bases (A, C, G, T) only;
    IUPAC ambiguity codes and N are excluded from numerators *and* denominators.
  * Functions return ``None`` when the statistic is undefined (empty denominator).
  * All positions returned are 0-based, half-open [start, end) unless stated otherwise.
  * Sliding windows (GC, GC skew, entropy) follow the single policy implemented in
    ``_windows`` and documented in docs/SCIENTIFIC_ASSUMPTIONS.md section "Windowing":
    every base is covered unless the caller explicitly opts out (``partial="drop"`` or
    ``allow_gaps=True``); a step larger than the window is rejected by default.
All inputs are expected to be upper-case DNA from ``preprocess_sequence``.
"""
from __future__ import annotations

import math
import re
from collections import Counter

from config import Settings, get_settings
from src.preprocessing.validation import COMPLEMENT, UNAMBIGUOUS

_NON_ACGT = re.compile(r"[^ACGT]+")
_COMPLEMENT_TABLE = str.maketrans(
    "".join(COMPLEMENT.keys()) + "".join(k.lower() for k in COMPLEMENT),
    "".join(COMPLEMENT.values()) + "".join(v.lower() for v in COMPLEMENT.values()),
)
MAX_K = 12


# --------------------------------------------------------------------------- strand
def complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT_TABLE)


def reverse_complement(seq: str) -> str:
    """Reverse complement with full IUPAC support (e.g. R<->Y, K<->M, N->N)."""
    unknown = set(seq) - set(COMPLEMENT) - set(k.lower() for k in COMPLEMENT)
    if unknown:
        raise ValueError(f"Cannot complement characters: {sorted(unknown)}")
    return complement(seq)[::-1]


# --------------------------------------------------------------------------- composition
def nucleotide_counts(seq: str) -> dict[str, int]:
    """Counts of A, C, G, T, N, other IUPAC ambiguity codes, and total length."""
    c = Counter(seq)
    a, cc, g, t, n = (c.get(x, 0) for x in "ACGTN")
    other = len(seq) - (a + cc + g + t + n)
    return {"A": a, "C": cc, "G": g, "T": t, "N": n, "other_ambiguous": other, "length": len(seq)}


def _definite(counts: dict[str, int]) -> int:
    return counts["A"] + counts["C"] + counts["G"] + counts["T"]


def gc_content(seq: str) -> float | None:
    """(G + C) / (A + C + G + T). Returns ``None`` if there are no unambiguous bases."""
    n = nucleotide_counts(seq)
    d = _definite(n)
    return (n["G"] + n["C"]) / d if d else None


def at_content(seq: str) -> float | None:
    n = nucleotide_counts(seq)
    d = _definite(n)
    return (n["A"] + n["T"]) / d if d else None


PARTIAL_POLICIES = ("include", "merge", "drop")


def windowed_gc(seq: str, window: int, step: int, *, partial: str = "include",
                allow_gaps: bool = False) -> list[tuple[int, int, float | None]]:
    """Sliding-window GC content as ``(start, end, gc)`` (0-based, half-open).

    Window layout and the handling of the partial final window are defined by
    :func:`_windows`. ``gc`` is ``None`` for a window with no unambiguous bases.
    """
    _check_window(window, step, partial, allow_gaps)
    return [(s, e, gc_content(seq[s:e])) for s, e in _windows(len(seq), window, step, partial)]


def _check_window(window: int, step: int, partial: str = "include", allow_gaps: bool = False) -> None:
    for name, value in (("window", window), ("step", step)):
        if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name} must be a positive integer, got {value!r}")
    if partial not in PARTIAL_POLICIES:
        raise ValueError(f"partial must be one of {PARTIAL_POLICIES}, got {partial!r}")
    if step > window and not allow_gaps:
        raise ValueError(
            f"step ({step}) is larger than window ({window}): windows would leave "
            f"{step - window} nt gaps between them and part of the sequence would not be analysed. "
            "Use step <= window, or pass allow_gaps=True to accept the gaps explicitly."
        )


def _windows(length: int, window: int, step: int, partial: str = "include") -> list[tuple[int, int]]:
    """Window coordinates ``(start, end)``, 0-based half-open, for a sequence of ``length`` nt.

    Layout: window ``i`` starts at ``i * step`` and spans ``window`` nt. Generation stops at the
    first window that reaches the end of the sequence, so no redundant windows are produced and,
    when ``step <= window``, every base lies in at least one window.

    Edge cases (all explicit, none silent):
      * ``length == 0``      -> no windows.
      * ``length <= window`` -> one window ``(0, length)``.
      * partial final window  -> if the last window would run past the end it is shortened to
        ``(start, length)``. ``partial`` selects what happens to it:
          - ``"include"`` (default): keep it with its true, shorter extent (end - start < window).
          - ``"merge"``:   remove it and extend the previous window to ``length``; every base is
            covered and no window is shorter than ``window``, but the last window can be up to
            ``step - 1`` nt longer than ``window``.
          - ``"drop"``:    remove it; the uncovered tail is then the caller's explicit choice.
      * ``step > window``    -> windows do not touch; the gap bases are never analysed. The public
        functions reject this unless ``allow_gaps=True``.
    """
    if length == 0:
        return []
    if length <= window:
        return [(0, length)]
    out: list[tuple[int, int]] = []
    s = 0
    while s < length:
        e = s + window
        if e >= length:
            out.append((s, length))
            break
        out.append((s, e))
        s += step
    if partial != "include" and out and out[-1][1] - out[-1][0] < window and len(out) > 1:
        out.pop()
        if partial == "merge":
            ps, _ = out[-1]
            out[-1] = (ps, length)
    return out


def window_coverage(windows: list[tuple[int, int]], length: int) -> dict:
    """Coverage summary for window coordinates: union of covered bases and partial-window facts."""
    covered, cursor = 0, 0
    for s, e in sorted(windows):
        s = max(s, cursor)
        if e > s:
            covered += e - s
            cursor = e
    sizes = [e - s for s, e in windows]
    return {
        "n_windows": len(windows),
        "sequence_nt": length,
        "covered_nt": covered,
        "uncovered_nt": length - covered,
        "shortest_window_nt": min(sizes) if sizes else 0,
        "longest_window_nt": max(sizes) if sizes else 0,
    }


# --------------------------------------------------------------------------- GC skew
def gc_skew(seq: str) -> float | None:
    """(G - C) / (G + C); ``None`` when G + C == 0. Range [-1, 1]."""
    g, c = seq.count("G"), seq.count("C")
    return (g - c) / (g + c) if (g + c) else None


def windowed_gc_skew(seq: str, window: int, step: int, *, partial: str = "include",
                     allow_gaps: bool = False) -> list[tuple[int, int, float | None]]:
    """Sliding-window GC skew, same window layout and ``partial`` policy as :func:`windowed_gc`."""
    _check_window(window, step, partial, allow_gaps)
    return [(s, e, gc_skew(seq[s:e])) for s, e in _windows(len(seq), window, step, partial)]


def cumulative_gc_skew(seq: str, window: int) -> list[tuple[int, float]]:
    """Cumulative sum of (G - C) over non-overlapping windows; returns (window_end, cumulative value).

    Note: cumulative skew minima/maxima are interpreted as replication origin/terminus
    mainly in bacterial genomes. No such interpretation is made by this software.
    """
    if window <= 0:
        raise ValueError("window must be positive")
    total, out = 0, []
    for s in range(0, len(seq), window):
        chunk = seq[s:s + window]
        total += chunk.count("G") - chunk.count("C")
        out.append((s + len(chunk), float(total)))
    return out


# --------------------------------------------------------------------------- k-mers
def kmer_counts(seq: str, k: int, canonical: bool = False) -> Counter:
    """Count overlapping k-mers made only of A/C/G/T (k-mers spanning ambiguity codes are skipped).

    With ``canonical=True`` each k-mer is merged with its reverse complement and
    reported as the lexicographically smaller of the two.
    """
    if not isinstance(k, int) or not 1 <= k <= MAX_K:
        raise ValueError(f"k must be an integer between 1 and {MAX_K}, got {k!r}")
    counts: Counter = Counter()
    for segment in _NON_ACGT.split(seq):
        if len(segment) < k:
            continue
        counts.update(segment[i:i + k] for i in range(len(segment) - k + 1))
    if not canonical:
        return counts
    merged: Counter = Counter()
    for kmer, n in counts.items():
        merged[min(kmer, reverse_complement(kmer))] += n
    return merged


def kmer_frequencies(counts: Counter) -> dict[str, float]:
    total = sum(counts.values())
    return {k: v / total for k, v in counts.items()} if total else {}


def cpg_observed_expected(seq: str) -> float | None:
    """CpG observed/expected = CpG_count * L / (C_count * G_count) using unambiguous length L.

    ``None`` if C or G is absent. Values near or above ~0.6 are conventionally associated
    with CpG-island-like composition, but this ratio alone does not identify islands.
    """
    n = nucleotide_counts(seq)
    if n["C"] == 0 or n["G"] == 0:
        return None
    return seq.count("CG") * _definite(n) / (n["C"] * n["G"])


# --------------------------------------------------------------------------- quality
def shannon_entropy(seq: str) -> float | None:
    """Shannon entropy (bits) over A/C/G/T composition; max 2.0. ``None`` if no unambiguous bases."""
    n = nucleotide_counts(seq)
    d = _definite(n)
    if d == 0:
        return None
    return -sum((n[b] / d) * math.log2(n[b] / d) for b in "ACGT" if n[b])


def longest_run(seq: str, bases: str | None = None) -> tuple[str, int, int] | None:
    """Longest run of a single repeated character as (character, length, start0); earliest wins ties.

    If ``bases`` is given, only those characters are considered. ``None`` if nothing qualifies.
    Only runs of length >= 2 are materialised (a profiled bottleneck at 1 Mb: matching every
    single character created ~750k match objects); a run of length 1 is the fallback.
    """
    best: tuple[str, int, int] | None = None
    for m in re.finditer(r"(.)\1+", seq):
        ch = m.group(1)
        if bases is not None and ch not in bases:
            continue
        length = m.end() - m.start()
        if best is None or length > best[1]:
            best = (ch, length, m.start())
    if best is not None:
        return best
    for i, ch in enumerate(seq):  # no repeated character at all: every run has length 1
        if bases is None or ch in bases:
            return (ch, 1, i)
    return None


def sequence_quality(seq: str, soft_masked_fraction: float = 0.0, settings: Settings | None = None,
                     entropy_window: int = 64) -> dict:
    """Quality metrics and human-readable flags. Flags are heuristics, not pass/fail criteria."""
    cfg = settings or get_settings()
    n = nucleotide_counts(seq)
    length = n["length"]
    ambiguous = n["N"] + n["other_ambiguous"]
    ambiguous_fraction = ambiguous / length if length else 0.0

    homo = longest_run(seq, bases="ACGT")
    n_run = longest_run(seq, bases="N")

    # Non-overlapping entropy windows covering every base. A final window shorter than half the
    # window size is merged into the previous one (entropy of a few bases is biased low and would
    # raise spurious low-complexity flags); a final window of at least half the size is kept as is.
    _check_window(entropy_window, entropy_window)
    windows = _windows(length, entropy_window, entropy_window, "include")
    if len(windows) > 1 and (windows[-1][1] - windows[-1][0]) * 2 < entropy_window:
        windows.pop()
        windows[-1] = (windows[-1][0], length)
    entropies = [e for e in (shannon_entropy(seq[s:t]) for s, t in windows) if e is not None]
    low_fraction = (
        sum(1 for e in entropies if e < cfg.low_complexity_entropy_bits) / len(entropies) if entropies else None
    )

    flags: list[str] = []
    if length < 50:
        flags.append(f"Very short sequence ({length} nt); statistics are unstable.")
    if ambiguous_fraction > cfg.max_ambiguous_fraction_warn:
        flags.append(f"High ambiguity content ({ambiguous_fraction:.1%} of positions).")
    if homo and homo[1] >= cfg.homopolymer_warn_length:
        flags.append(f"Long homopolymer run: {homo[0]} x{homo[1]} starting at position {homo[2] + 1}.")
    if low_fraction:
        flags.append(f"{low_fraction:.1%} of {entropy_window}-nt windows have low complexity "
                     f"(entropy < {cfg.low_complexity_entropy_bits} bits).")
    if soft_masked_fraction > 0:
        flags.append(f"{soft_masked_fraction:.1%} of the input was soft-masked (lower-case).")

    return {
        "length": length,
        "ambiguous_count": ambiguous,
        "ambiguous_fraction": ambiguous_fraction,
        "longest_homopolymer": {"base": homo[0], "length": homo[1], "start_1based": homo[2] + 1} if homo else None,
        "longest_n_run": {"length": n_run[1], "start_1based": n_run[2] + 1} if n_run else None,
        "global_entropy_bits": shannon_entropy(seq),
        "entropy_window": entropy_window,
        "entropy_window_coverage": window_coverage(windows, length),
        "entropy_window_policy": "non-overlapping; final window kept if >= half the window, else merged into the previous window",
        "low_complexity_window_fraction": low_fraction,
        "soft_masked_fraction": soft_masked_fraction,
        "flags": flags,
    }
