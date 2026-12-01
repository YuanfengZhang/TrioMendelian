#!/usr/bin/env python3
"""Build a tagged interval index using stratify-prepare-sort from PATH."""

from contextlib import nullcontext
import gzip
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from typing import BinaryIO

HEADER = struct.Struct('=IqqI')
DECIMAL = re.compile('[0-9]+')


def stream_bed(bed: Path, source: str, idx: int, pipe: BinaryIO) -> None:
    with bed.open('rb') as probe:
        compressed = probe.read(2) == b'\x1f\x8b'
    with (gzip.open if compressed else open)(bed, 'rt', encoding='utf-8') as handle:
        for line, raw in enumerate(handle, 1):
            if raw.startswith('#') or not raw.strip():
                continue
            fields = raw.rstrip('\r\n').split('\t', 3)
            if (
                len(fields) < 3
                or not fields[0].strip()
                or not DECIMAL.fullmatch(fields[1])
                or not DECIMAL.fullmatch(fields[2])
                or not (lo := int(fields[1])) < (hi := int(fields[2])) <= 2**63 - 1
            ):
                raise ValueError(f'{source}:{line}: invalid BED interval')
            chrom = fields[0].encode()
            pipe.write(HEADER.pack(len(chrom), lo, hi, idx) + chrom)


def prepare(manifest: Path, output: Path, beds: list[Path]) -> None:
    kernel = shutil.which('stratify-prepare-sort')
    if kernel is None:
        raise FileNotFoundError('install stratify-prepare-sort on PATH')
    kernel = os.path.abspath(kernel)
    labels: set[str] = set()
    rows = manifest.read_text().splitlines()
    if not rows or len(rows) != len(beds):
        raise ValueError('Empty manifest or BED count mismatch')
    with (
        tempfile.TemporaryDirectory(dir='.', prefix='.stratify-') as work,
        (
            nullcontext(sys.stdout.buffer)
            if output == Path('/dev/stdout')
            else tempfile.NamedTemporaryFile(dir=output.parent, delete=False)
        ) as out,
    ):
        try:
            sources: list[str] = []
            for row in rows:
                label, source = row.split('\t')
                if not label.strip() or not source.strip() or label in labels:
                    raise ValueError('Invalid or duplicate manifest label')
                labels.add(label)
                sources.append(source)
                out.write(f'L\t{label}\n'.encode())
            out.flush()
            with subprocess.Popen(
                [kernel], cwd=work, stdin=subprocess.PIPE, stdout=out
            ) as proc:
                assert proc.stdin is not None
                try:
                    for idx, bed in enumerate(beds):
                        stream_bed(bed, sources[idx], idx, proc.stdin)
                    proc.stdin.close()
                    if proc.wait():
                        raise RuntimeError('stratify-prepare-sort failed')
                except BaseException:
                    proc.kill()
                    raise
            if output == Path('/dev/stdout'):
                return
            out.close()
            os.replace(out.name, output)
        finally:
            if output != Path('/dev/stdout'):
                Path(out.name).unlink(missing_ok=True)


if __name__ == '__main__':
    prepare(Path(sys.argv[1]), Path(sys.argv[2]), list(map(Path, sys.argv[3:])))
