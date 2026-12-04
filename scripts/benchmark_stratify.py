"""Linux stratification benchmark: python benchmark_stratify.py DIR PY_EXE C_EXE [--records 3000000].

Use an empty private DIR, or resume a directory with unchanged inputs/executables.
Requires pysam, psutil and PyArrow. Files retain every measured result for independent inspection.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import resource
import statistics
import subprocess
import sys
import time

import psutil
import pysam


def digest(path: Path) -> str:
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def inputs(root: Path, n: int, shape: str) -> Path:
    out = root / f'{shape}-{n}.vcf.gz'
    if Path(str(out) + '.tbi').exists():
        return out
    rng = random.Random(20261129)
    counts = [n // 22] * 22 if shape == 'balanced' else [n * 7 // 10] + [n * 3 // 210] * 21
    counts[-1] += n - sum(counts)
    with pysam.BGZFile(str(out), 'wb') as handle:
        handle.write(('##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c},length=130000000>\n' for c in range(1, 23))
                      + '##INFO=<ID=MC_STATUS,Number=1,Type=String,Description="Status">\n'
                      + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n').encode())
        for c, count in enumerate(counts, 1):
            for i in range(count):
                pos = 1 + 129999990 * i // count
                state = rng.choice(('consistent', 'consistent', 'consistent', 'violation', 'unsupported', 'not_evaluable'))
                ref, alt = rng.choice((('A', 'G'), ('C', 'T'), ('AC', 'A'), ('A', 'AT'), ('AAC', 'AC,AGC')))
                handle.write(f'{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tMC_STATUS={state}\tGT\t0/1\t0/0\t0/1\n'.encode())
    pysam.tabix_index(str(out), preset='vcf', force=True)
    return out


def index(root: Path, labels: int) -> Path:
    path = root / f'{labels}.idx'
    rows = sorted((str(c), start + j * 997, start + j * 997 + 350000, j)
                  for c in range(1, 23) for j in range(labels) for start in range(0, 130000000, 1000000))
    path.write_text(''.join(f'L\ts{j}\n' for j in range(labels))
                    + ''.join(f'I\t{c}\t{a}\t{b}\t{j}\n' for c, a, b, j in rows))
    return path


def measure(cmd: list[str], cpus: list[int]) -> dict:
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    child = subprocess.Popen(cmd, preexec_fn=lambda: os.sched_setaffinity(0, cpus))
    proc = psutil.Process(child.pid)
    peak = 0
    while child.poll() is None:
        rss = 0
        try:
            for p in [proc, *proc.children(recursive=True)]:
                try:
                    rss += p.memory_info().rss
                except psutil.NoSuchProcess:
                    pass
        except psutil.NoSuchProcess:
            pass
        peak = max(peak, rss)
        time.sleep(.02)
    if child.returncode:
        raise subprocess.CalledProcessError(child.returncode, cmd)
    wall = time.perf_counter() - start
    end = resource.getrusage(resource.RUSAGE_CHILDREN)
    return dict(wall=wall, cpu=end.ru_utime+end.ru_stime-usage.ru_utime-usage.ru_stime, rss_mib=peak/2**20)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path); p.add_argument('python', type=Path); p.add_argument('c', type=Path)
    p.add_argument('--records', type=int, default=3000000); p.add_argument('--generate-only', action='store_true')
    a = p.parse_args(); root = a.root.resolve(); root.mkdir(parents=True, exist_ok=True)
    shapes = {s: inputs(root, a.records, s) for s in ('balanced', 'skewed')}
    indexes = {k: index(root, k) for k in (3, 32)}
    packed: dict[int, Path] = {}
    wrapper = Path(__file__).resolve().parents[1] / 'bin' / 'stratify-index'
    for k, tagged in indexes.items():
        packed[k] = tagged.with_suffix('.parquet')
        with tagged.open('rb') as stream:
            subprocess.run(['bash', str(wrapper), 'pack', str(packed[k])], stdin=stream,
                           env={**os.environ, 'ARROW_PYTHON': sys.executable}, check=True)
    if a.generate_only:
        return
    cpus = sorted(os.sched_getaffinity(0))[:8]
    exes = {'python': a.python.resolve(), 'c': a.c.resolve()}
    signature = {str(x): digest(x) for x in (*shapes.values(), *indexes.values(), *packed.values(), *exes.values())}
    signature.update(cpus=cpus, pysam=pysam.__version__, htslib=pysam.__samtools_version__)
    meta = root / 'signature.json'
    if meta.exists() and json.loads(meta.read_text()) != signature:
        raise ValueError('Inputs, executable, or CPU allocation changed; use a new output directory')
    meta.write_text(json.dumps(signature, indent=2))
    log = root / 'runs.jsonl'
    rows = [json.loads(line) for line in log.read_text().splitlines()] if log.exists() else []
    for shape, vcf in shapes.items():
        for k, idx in indexes.items():
            hashes = {r['digest'] for r in rows if r['shape']==shape and r['labels']==k}
            for w in (1, 2, 4, 8):
                if w > len(cpus): continue
                for rep in range(4):  # zero is an untimed-in-summary warmup pair
                    for name in (('python','c') if rep%2==0 else ('c','python')):
                        key = dict(shape=shape, labels=k, workers=w, rep=rep, backend=name)
                        if any(all(r[t]==v for t,v in key.items()) for r in rows): continue
                        output = root / f'{shape}-{k}-{w}-{rep}-{name}.tsv'
                        result = measure([str(exes[name]), '--index', str(packed[k] if name == 'c' else idx), '--vcf', str(vcf), '--workers', str(w), '--output', str(output)], cpus[:w])
                        h = digest(output); hashes.add(h)
                        if len(hashes)!=1: raise ValueError(f'Output mismatch: {output}')
                        row = dict(**key, **result, digest=h); rows.append(row)
                        with log.open('a') as file: file.write(json.dumps(row)+'\n')
    lines = ['shape\tlabels\tworkers\tbackend\tmedian_s\tmin_s\tmax_s\trecords_s\tcpu_s\tpeak_sum_rss_MiB\tspeedup']
    for s in shapes:
        for k in indexes:
            for b in exes:
                baseline = None
                for w in (1,2,4,8):
                    group = [r for r in rows if (r['shape'],r['labels'],r['backend'],r['workers'])==(s,k,b,w) and r['rep']]
                    if not group: continue
                    times = [r['wall'] for r in group]; m=statistics.median(times); baseline=baseline or m
                    vals=(s,k,w,b,m,min(times),max(times),a.records/m,statistics.median(r['cpu'] for r in group),statistics.median(r['rss_mib'] for r in group),baseline/m)
                    lines.append('\t'.join(f'{x:.4f}' if isinstance(x,float) else str(x) for x in vals))
    (root/'summary.tsv').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    main()
