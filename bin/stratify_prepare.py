#!/usr/bin/env python3
"""Build a tagged interval index from manifest-ordered staged BEDs."""
import gzip
from pathlib import Path
import re
import sys


def prepare(manifest: Path, output: Path, beds: list[Path]) -> None:
    labels: list[str] = []
    intervals: list[tuple[str, int, int, int]] = []
    for idx, (row, bed) in enumerate(zip(manifest.read_text().splitlines(), beds, strict=True)):
        label, source = row.split('\t')
        if not label.strip() or not source.strip() or label in labels:
            raise ValueError(f'Invalid or duplicate manifest label at row {idx + 1}')
        labels.append(label)
        with bed.open('rb') as stream:
            compressed = stream.read(2) == b'\x1f\x8b'
        spans: list[tuple[str, int, int]] = []
        with (gzip.open if compressed else open)(bed, 'rt', encoding='utf-8') as handle:
            for line, raw in enumerate(handle, 1):
                if not raw.strip() or raw.startswith('#'):
                    continue
                fields = raw.rstrip('\r\n').split('\t')
                if (len(fields) < 3 or not fields[0].strip() or
                    not all(re.fullmatch('[0-9]+', x) for x in fields[1:3]) or
                    not int(fields[1]) < int(fields[2]) <= 2**63 - 1):
                    raise ValueError(f'{source}:{line}: invalid BED interval')
                spans.append((fields[0], int(fields[1]), int(fields[2])))
        for chrom, start, end in sorted(spans):
            if intervals and intervals[-1][3] == idx and intervals[-1][0] == chrom and start <= intervals[-1][2]:
                _, left, right, _ = intervals[-1]
                intervals[-1] = chrom, left, max(right, end), idx
            else:
                intervals.append((chrom, start, end, idx))
    if not labels:
        raise ValueError('Empty stratification manifest')
    with output.open('w', encoding='utf-8') as out:
        for label in labels:
            out.write(f'L\t{label}\n')
        for chrom, start, end, idx in sorted(intervals):
            out.write(f'I\t{chrom}\t{start}\t{end}\t{idx}\n')


if __name__ == '__main__':
    prepare(Path(sys.argv[1]), Path(sys.argv[2]), list(map(Path, sys.argv[3:])))
