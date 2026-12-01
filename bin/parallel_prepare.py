#!/usr/bin/env python3
"""Prepare independent strata concurrently and merge already sorted runs."""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def build_layer(job: tuple[int, str, Path, Path, Path]) -> Path:
    idx, row, bed, builder, root = job
    work = root / str(idx)
    work.mkdir()
    manifest = work / 'layer.tsv'
    manifest.write_text(row + '\n')
    result = work / 'sorted.run'
    # Restore the manifest ID after the single-layer builder merges intervals.
    with (
        result.open('wb') as out,
        subprocess.Popen(
            [sys.executable, builder, manifest, '/dev/stdout', bed],
            cwd=work,
            stdout=subprocess.PIPE,
        ) as proc,
    ):
        assert proc.stdout is not None
        try:
            subprocess.run(
                [
                    'awk',
                    '-F',
                    '\t',
                    '-v',
                    f'id={idx}',
                    'BEGIN{OFS="\t"} NR==1 && $1=="L"{next} NF!=5 || $1!="I"{exit 1} {$5=id;print}',
                ],
                stdin=proc.stdout,
                stdout=out,
                check=True,
            )
        finally:
            proc.stdout.close()
        if proc.wait():
            raise RuntimeError(f'BED preparation failed: {bed}')
    return result


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--workers', type=int, required=True)
    p.add_argument('builder', type=Path)
    p.add_argument('manifest', type=Path)
    p.add_argument('beds', nargs='+', type=Path)
    args = p.parse_args()
    rows = args.manifest.read_text().splitlines()
    labels = [r.split('\t')[0] for r in rows]
    if (
        args.workers < 1
        or not rows
        or len(rows) != len(args.beds)
        or len(set(labels)) != len(rows)
    ):
        p.error('Invalid worker count or manifest')
    with tempfile.TemporaryDirectory(dir='.', prefix='.parallel-') as tmp:
        jobs = [
            (i, row, bed.absolute(), args.builder.resolve(), Path(tmp).resolve())
            for i, (row, bed) in enumerate(zip(rows, args.beds, strict=True))
        ]
        with ThreadPoolExecutor(max_workers=min(len(rows), args.workers)) as pool:
            runs = list(
                pool.map(build_layer, sorted(jobs, key=lambda j: -j[2].stat().st_size))
            )
        for label in labels:
            print(f'L\t{label}')
        sys.stdout.flush()
        subprocess.run(
            [
                'sort',
                '-m',
                '-t',
                '\t',
                '-k2,2',
                '-k3,3n',
                '-k4,4n',
                '-k5,5n',
                '-T',
                tmp,
                '--',
                *runs,
            ],
            env={**os.environ, 'LC_ALL': 'C'},
            check=True,
        )


if __name__ == '__main__':
    main()
