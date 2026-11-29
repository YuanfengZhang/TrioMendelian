"""Measure the shared preparer separately; recover the input BEDs from benchmark indices."""
import csv
from pathlib import Path
import sys
from benchmark_stratify import digest, measure
import os


def run(root: Path, prepare: Path) -> None:
    with (root / 'prepare.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(('labels', 'intervals', 'rep', 'wall_s', 'cpu_s', 'peak_sum_rss_MiB', 'sha256'))
        for k in (3, 32):
            index = root / f'{k}.idx'
            beds = [[] for _ in range(k)]
            for line in index.read_text().splitlines()[k:]:
                _, c, a, b, j = line.split('\t'); beds[int(j)].append(f'{c}\t{a}\t{b}\n')
            paths = [root / f'layer-{i}.bed' for i in range(k)]
            for bed, path in zip(beds, paths, strict=True): path.write_text(''.join(bed))
            manifest = root / f'manifest-{k}.tsv'
            manifest.write_text(''.join(f's{i}\t{p.name}\n' for i,p in enumerate(paths)))
            for rep in range(4):
                out = root / f'prepared-{k}.tsv'
                row = measure([sys.executable, str(prepare), str(manifest), str(out), *map(str,paths)],
                              [min(os.sched_getaffinity(0))])
                if out.read_bytes() != index.read_bytes(): raise ValueError('prepared index differs')
                writer.writerow((k, sum(map(len,beds)), rep, row['wall'], row['cpu'], row['rss_mib'], digest(out)))


if __name__ == '__main__':
    run(Path(sys.argv[1]), Path(sys.argv[2]))
