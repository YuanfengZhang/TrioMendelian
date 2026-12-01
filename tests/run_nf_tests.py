#!/usr/bin/env python3
"""Schedule native nf-test singleton shards on POSIX (Python 3.11+)."""
import argparse
import asyncio
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ('assets', 'bin', 'conf', 'lib', 'modules', 'resources', 'subworkflows',
          'docs', 'scripts', 'tests', 'tools', 'workflows', 'main.nf', 'nextflow.config', 'nf-test.config',
          'nextflow_schema.json', '.nftignore')
ANSI = re.compile(r'\x1b\[[0-9;]*m')
CASE = re.compile(r"^\s*Test \[([a-f0-9]+)\] '(.*)'", re.M)


def save(path: Path, data: object) -> None:
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, indent=2) + '\n')
    tmp.replace(path)


def project(source: Path, dest: Path) -> None:
    dest.mkdir()
    for name in INPUTS:
        item = source / name
        if item.is_dir():
            shutil.copytree(item, dest / name)
        elif item.is_file():
            shutil.copy2(item, dest / name)


async def execute(folder: Path, paths: list[str], flags: list[str]) -> int:
    tmp = folder / 'tmp'
    tmp.mkdir(exist_ok=True)
    env = dict(os.environ, NFT_WORKDIR=str(folder / '.nf-test'), NXF_WORK=str(folder / 'work'),
               NXF_CACHE_DIR=str(folder / '.nextflow/cache'), NXF_OFFLINE='true', TMPDIR=str(tmp),
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               JAVA_TOOL_OPTIONS=os.environ.get('JAVA_TOOL_OPTIONS', '') +
               f' -XX:ActiveProcessorCount=2 -Djava.io.tmpdir="{tmp}"')
    with (folder / 'console.log').open('wb') as log:
        spawn = asyncio.create_task(asyncio.create_subprocess_exec('nf-test', 'test', *paths, '--ci', *flags,
                cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, start_new_session=True))
        try:
            proc = await asyncio.shield(spawn)
            return await proc.wait()
        except asyncio.CancelledError:
            proc = await spawn
            for sig in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(proc.pid, sig)
                except ProcessLookupError:
                    break
                if sig == signal.SIGTERM:
                    await asyncio.sleep(2)
            await proc.wait()
            raise


def console(folder: Path) -> str:
    return ANSI.sub('', (folder / 'console.log').read_text(errors='replace'))


def identities(text: str) -> list[tuple[str, str]]:
    # nf-test 0.9.5 hashes absolute paths; use suite/name across copies.
    result = []
    suite = ''
    for line in text.splitlines():
        match = CASE.match(line)
        if match:
            name = match[2]
            key = hashlib.sha256((suite + '\0' + name).encode()).hexdigest()[:16]
            result.append((key, name))
        elif line and not line[0].isspace():
            suite = line.strip()
    return result


async def run(args: argparse.Namespace) -> int:
    base = ROOT / '.local/validation'
    if subprocess.run(['git', 'check-ignore', '-q', '.local/probe'], cwd=ROOT).returncode or subprocess.check_output(
            ['git', 'ls-files', '--', '.local'], cwd=ROOT):
        raise ValueError('Require an ignored, untracked .local/ directory')
    base.mkdir(parents=True, exist_ok=True)
    run_dir = Path(tempfile.mkdtemp(prefix='nf-cases-', dir=base))
    print(run_dir, flush=True)
    seed = run_dir / 'discovery'
    project(ROOT, seed)
    paths = sorted(str(p.relative_to(seed)) for top in ('modules', 'subworkflows', 'tests')
                   for p in (seed / top).rglob('*.nf.test'))
    if not paths or await execute(seed, paths, ['--dry-run']):
        raise ValueError(f'Discovery failed: {seed}/console.log')
    summary = console(seed)
    listing = identities(summary)
    ids = [case for case, _ in listing]
    if not ids or len(set(ids)) != len(ids) or not re.search(rf'SUCCESS:\s+Executed {len(ids)} tests?\b', summary):
        raise ValueError('Incomplete or ambiguous native discovery')
    records = {case: dict(id=case, name=name, shard=f'{i}/{len(ids)}', status='pending')
               for i, (case, name) in enumerate(listing, 1)}
    save(run_dir / 'manifest.json', list(records.values()))
    selected = set(args.case or ids)
    if args.retry:
        selected = {r['id'] for r in json.loads(args.retry.read_text()) if r['status'] != 'passed'}
    if selected - records.keys():
        raise ValueError(f'Unknown IDs: {selected - records.keys()}')
    rows = [r for k, r in records.items() if k in selected]
    results = run_dir / 'results.json'
    if args.dry_run:
        for row in rows:
            print(row['id'], row['shard'], row['name'])
        return 0
    gate = asyncio.Semaphore(args.jobs)

    async def worker(row: dict) -> None:
        async with gate:
            folder = run_dir / row['id']
            try:
                project(seed, folder)
                flags = ['--shard=' + row['shard']]
                if await execute(folder, paths, flags + ['--dry-run']) or identities(console(folder)) != [(row['id'], row['name'])]:
                    raise ValueError('singleton selection mismatch')
                (folder / 'console.log').rename(folder / 'selection.log')
                rc = await execute(folder, paths, flags + ['--junitxml=results.xml'])
                row['returncode'] = rc
                tests = ET.parse(folder / 'results.xml').getroot().findall('.//testcase')
                ok = not rc and len(tests) == 1 and not any(tests[0].find(k) is not None for k in ('error', 'failure', 'skipped'))
                row['status'] = 'passed' if ok else 'failed'
            except Exception as exc:
                row.update(status='failed', error=str(exc))
            finally:
                save(results, rows)
                print(row['id'], row['status'], flush=True)

    save(results, rows)
    await asyncio.gather(*(worker(r) for r in rows))
    return int(any(r['status'] != 'passed' for r in rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=range(1, 61), default=1, metavar='1..60')
    parser.add_argument('--dry-run', action='store_true')
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument('--case', action='append', metavar='ID')
    selection.add_argument('--retry', type=Path, metavar='RESULTS_JSON')
    try:
        raise SystemExit(asyncio.run(run(parser.parse_args())))
    except KeyboardInterrupt:
        raise SystemExit(130)
