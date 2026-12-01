"""Matched local Docker stage timing (no pull, no network, frozen inputs).

python time_native_stages.py config.json OUT
Config: cpus='0-7', memory='128g', stages=[{name, inputs:{mount_name:absolute_path},
left:{image:'sha256:...',argv:[...]}, right:{image,argv}}]. Inputs mounted read-only
at /in/<mount_name>; each launch has a fresh /out working directory. To separate
kernel-only from sort/compress, define separate paired stages with frozen inputs.
Linux cgroup v2 required. Image must contain /bin/sh and coreutils. Disk output retained.
"""

import csv
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time
import fcntl

# Read inside container to include every subprocess (host docker CLI rusage does not).
PROBE = """set -eu
cd /out
cat /sys/fs/cgroup/cpu.stat > cpu.before
cat /sys/fs/cgroup/io.stat > io.before
date +%s%N > start.ns
"$@"
date +%s%N > end.ns
cat /sys/fs/cgroup/cpu.stat > cpu.after
cat /sys/fs/cgroup/io.stat > io.after
cat /sys/fs/cgroup/memory.peak > peak.bytes
"""


def probe(folder: Path) -> dict:
    def cpu(suffix: str) -> int:
        return int(
            dict(
                l.split() for l in (folder / f'cpu.{suffix}').read_text().splitlines()
            )['usage_usec']
        )

    def io(suffix: str) -> dict:
        out = {}
        for line in (folder / f'io.{suffix}').read_text().splitlines():
            for term in line.split()[1:]:
                key, value = term.split('=')
                out[key] = out.get(key, 0) + int(value)
        return out

    before = io('before')
    after = io('after')
    return dict(
        seconds=(
            int((folder / 'end.ns').read_text())
            - int((folder / 'start.ns').read_text())
        )
        / 1e9,
        cpu_s=(cpu('after') - cpu('before')) / 1e6,
        peak_bytes=int((folder / 'peak.bytes').read_text()),
        io={k: v - before.get(k, 0) for k, v in after.items()},
    )


def digest(p: Path) -> str:
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def main() -> None:
    cfg = json.loads(Path(sys.argv[1]).read_text())
    out = Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    lock = (out / 'run.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    identity = {'config': cfg, 'inputs': {}, 'runner': digest(Path(__file__))}
    files = set()
    for stage in cfg['stages']:
        for path in stage['inputs'].values():
            p = Path(path).resolve()
            files.update(
                [p] if p.is_file() else [f for f in p.rglob('*') if f.is_file()]
            )
            if not p.exists():
                raise FileNotFoundError(path)
        for side in ('left', 'right'):
            image = stage[side]['image']
            actual = subprocess.check_output(
                ['docker', 'image', 'inspect', '--format', '{{.Id}}', image], text=True
            ).strip()
            if image != actual:
                raise ValueError('Use immutable image ID, not mutable tag')
    identity['inputs'] = {str(p): digest(p) for p in sorted(files)}
    meta = out / 'inputs.json'
    if meta.exists() and json.loads(meta.read_text()) != identity:
        raise ValueError('Changed inputs, image, commands or runner')
    meta.write_text(json.dumps(identity, indent=2))
    log = out / 'runs.jsonl'
    rows = list(map(json.loads, log.read_text().splitlines())) if log.exists() else []
    for stage in cfg['stages']:
        for rep in range(4):
            for side in ('left', 'right') if rep % 2 == 0 else ('right', 'left'):
                key = f'{stage["name"]}-{rep}-{side}'
                folder = out / key
                if any(r['key'] == key for r in rows):
                    continue
                # An interrupted trial never reuses its possibly partial working directory.
                folder = (
                    folder
                    if not folder.exists()
                    else out / (key + '-' + str(time.time_ns()))
                )
                folder.mkdir()
                (folder / 'tmp').mkdir()
                cmd = [
                    'docker',
                    'run',
                    '--rm',
                    '--pull=never',
                    '--network=none',
                    '--user',
                    f'{os.getuid()}:{os.getgid()}',
                    '--cpuset-cpus',
                    cfg['cpus'],
                    '--memory',
                    cfg['memory'],
                    '-e',
                    'TMPDIR=/out/tmp',
                    '-v',
                    f'{folder}:/out',
                    '-w',
                    '/out',
                ]
                for k, v in stage['inputs'].items():
                    cmd += ['-v', f'{Path(v).resolve()}:/in/{k}:ro']
                cmd += [
                    '--entrypoint',
                    '/bin/sh',
                    stage[side]['image'],
                    '-c',
                    PROBE,
                    'probe',
                    *stage[side]['argv'],
                ]
                start = time.monotonic()
                with (
                    (folder / 'stdout').open('w') as stdout,
                    (folder / 'stderr').open('w') as stderr,
                ):
                    subprocess.run(cmd, stdout=stdout, stderr=stderr, check=True)
                row = dict(
                    stage=stage['name'],
                    side=side,
                    rep=rep,
                    key=key,
                    work=str(folder),
                    docker_wall_s=time.monotonic() - start,
                    **probe(folder),
                )
                with log.open('a') as f:
                    f.write(json.dumps(row) + '\n')
                    f.flush()
                    os.fsync(f.fileno())
                rows.append(row)
    with (out / 'summary.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(
            (
                'stage',
                'side',
                'median_s',
                'min_s',
                'max_s',
                'median_cpu_s',
                'median_cgroup_peak_bytes',
                'median_read_bytes',
                'median_write_bytes',
            )
        )
        for stage in cfg['stages']:
            for side in ('left', 'right'):
                g = [
                    r
                    for r in rows
                    if r['stage'] == stage['name'] and r['side'] == side and r['rep']
                ]
                assert len(g) == 3
                wall = [r['seconds'] for r in g]
                w.writerow(
                    (
                        stage['name'],
                        side,
                        statistics.median(wall),
                        min(wall),
                        max(wall),
                        statistics.median(r['cpu_s'] for r in g),
                        statistics.median(r['peak_bytes'] for r in g),
                        *(
                            statistics.median(r['io'].get(k, 0) for r in g)
                            for k in ('rbytes', 'wbytes')
                        ),
                    )
                )


if __name__ == '__main__':
    main()
