"""In-memory interval index for efficient GTF feature overlap queries."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable

from .exceptions import AnnotationFormatError, AssemblyMismatchError
from .gencode import GTFRecord
from .models import GenomicInterval, SUPPORTED_ASSEMBLY


@dataclass(frozen=True)
class _ChromosomeBucket:
    records: tuple[GTFRecord, ...]
    starts: tuple[int, ...]
    prefix_max_ends: tuple[int, ...]


class GTFIntervalIndex:
    """Index GTF rows by chromosome and interval start.

    A prefix-maximum-end array allows queries to skip records that cannot
    overlap the requested interval, including when annotation intervals nest.
    The index retains all records and does not merge overlapping features.
    """

    def __init__(
        self,
        records: Iterable[GTFRecord],
        *,
        assembly: str = SUPPORTED_ASSEMBLY,
        feature: str | None = None,
    ) -> None:
        if assembly != SUPPORTED_ASSEMBLY:
            raise AssemblyMismatchError(
                f"unsupported index assembly {assembly!r}; expected {SUPPORTED_ASSEMBLY}"
            )
        grouped: dict[str, list[tuple[int, int, GTFRecord]]] = defaultdict(list)
        for record in records:
            if feature is not None and record.feature != feature:
                continue
            if record.strand not in {"+", "-"}:
                raise AnnotationFormatError(
                    f"GTF line {record.line_number}: interval index requires a stranded feature"
                )
            interval = record.interval
            grouped[record.seqname].append((interval.start, interval.end, record))

        self.assembly = assembly
        self.feature = feature
        self._buckets: dict[str, _ChromosomeBucket] = {}
        for chromosome, entries in grouped.items():
            entries.sort(key=lambda item: (item[0], item[1], item[2].line_number))
            max_end = 0
            prefix_max_ends: list[int] = []
            for _, end, _ in entries:
                max_end = max(max_end, end)
                prefix_max_ends.append(max_end)
            self._buckets[chromosome] = _ChromosomeBucket(
                records=tuple(entry[2] for entry in entries),
                starts=tuple(entry[0] for entry in entries),
                prefix_max_ends=tuple(prefix_max_ends),
            )

    def query(
        self,
        interval: GenomicInterval,
        *,
        strand: str | None = None,
        feature: str | None = None,
    ) -> tuple[GTFRecord, ...]:
        """Return all records overlapping an interval, in stable coordinate order."""
        if interval.assembly != self.assembly:
            raise AssemblyMismatchError(
                f"query assembly {interval.assembly!r} does not match index {self.assembly!r}"
            )
        if strand is not None and strand not in {"+", "-"}:
            raise ValueError("strand filter must be '+' or '-'")
        bucket = self._buckets.get(interval.chromosome)
        if bucket is None:
            return ()

        stop = bisect_left(bucket.starts, interval.end)
        first = bisect_right(bucket.prefix_max_ends, interval.start)
        matches = []
        for record in bucket.records[first:stop]:
            candidate = record.interval
            if candidate.end <= interval.start:
                continue
            if strand is not None and record.strand != strand:
                continue
            if feature is not None and record.feature != feature:
                continue
            matches.append(record)
        return tuple(matches)

    def __len__(self) -> int:
        return sum(len(bucket.records) for bucket in self._buckets.values())

    @property
    def chromosomes(self) -> tuple[str, ...]:
        """Chromosome names represented in this index, in lexical order."""
        return tuple(sorted(self._buckets))
