#!/usr/bin/env python3
"""Real Docker integration: mixed batch, publication, content cache and preflight."""
from __future__ import annotations

import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def exercise(run: Path) -> None:
    fixture = ROOT / 'tests/data'
    with (run / 'batch.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(['child', 'mother', 'father', 'child_gender', 'type', 'outdir'])
        for kind, ext in [('sm', '.vcf'), ('sv', '.sv.vcf')]:
            writer.writerow([fixture / (role + ext) for role in ('child', 'mother', 'father')] + ['female', kind, kind])
    for name in ('plain', 'packed'):
        (run / name).mkdir()
    bed = run / 'plain/regions.bed'
    bed.write_text('chr1\t0\t99999\n')
    (run / 'packed/regions.bed').write_bytes(gzip.compress(b''))
    manifest = run / 'manifest.tsv'
    manifest.write_text('covered\tplain/regions.bed\nempty\tpacked/regions.bed\n')
    def launch(*extra: str, valid: bool = True) -> list[dict[str, str]]:
        result = subprocess.run(['nextflow', 'run', str(ROOT / 'main.nf'), '-profile', 'docker', '-w', 'work',
                                 '--input', 'batch.csv', '--fasta', str(fixture / 'reference.fa'), '--outdir', 'reports',
                                 '--sm-tools', 'bcftools,vbt', '--sv-merge', 'survivor', *extra], cwd=run)
        assert (result.returncode == 0) == valid, result.returncode
        with (run / 'reports/pipeline_info/trace.tsv').open() as stream:
            return list(csv.DictReader(stream, delimiter='\t'))
    disabled = launch()
    assert not any('STRATIFY_' in row['name'] for row in disabled)
    assert not list(run.glob('*/**/stratification.tsv'))
    args = ('-resume', '--stratification', str(manifest), '--stratification-workers', '2')
    enabled = launch(*args)
    assert sum('STRATIFY_PREPARE' in r['name'] for r in enabled) == 1
    for d in ('sm/sm/bcftools', 'sm/sm/vbt', 'sv/sv/survivor/python'):
        metrics = json.loads((run / d / 'metrics.json').read_text())
        with (run / d / 'stratification.tsv').open() as stream:
            all_hits, empty = csv.DictReader(stream, delimiter='\t')
        assert all_hits['stratum'] == 'covered' and empty['stratum'] == 'empty'
        for k in ('total', 'consistent', 'violation', 'not_evaluable', 'unsupported', 'evaluable'):
            assert int(all_hits[k]) == metrics[k] and empty[k] == '0'
        assert empty['consistency_rate'] == empty['evaluable_fraction'] == 'NA'
    resumed = launch(*args)
    assert all(r['status'] == 'CACHED' for r in resumed)
    times = bed.stat()
    bed.write_text('chr2\t0\t99999\n')
    os.utime(bed, ns=(times.st_atime_ns, times.st_mtime_ns))
    changed = launch(*args)
    assert len([r for r in changed if 'STRATIFY_' in r['name']]) == 4
    assert all(r['status'] == ('COMPLETED' if 'STRATIFY_' in r['name'] else 'CACHED') for r in changed)
    assert '\ncovered\t0\t' in (run / 'sm/sm/vbt/stratification.tsv').read_text()
    bed.write_text('chr1\t8\t8\n')
    failed = launch(*args, valid=False)
    assert failed and all('STRATIFY_PREPARE' in r['name'] for r in failed)


if __name__ == '__main__':
    parent = ROOT / '.local/validation'
    parent.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix='stratification-', dir=parent))
    print(f'Integration workspace: {run}', flush=True)
    exercise(run)
