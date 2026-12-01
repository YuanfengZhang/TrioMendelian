"""Fail-closed, resumable full-stream differential audit. Usage: audit_native.py CONFIG OUTPUT.

CONFIG maps left/right to identically shaped maps of logical artifact IDs to paths.
Required IDs are returned by required(); optional IDs use prefixes vcf:, json:, bytes:.
Compression layout, header fileDate and JSON formatting/key order are non-scientific.
Only bcftools command Date suffixes and explicitly paired task directories are normalized;
optional config workdir_pairs is a list of [left_task_directory,right_task_directory].
Nothing else (including declared versions, commands or paths) is silently normalized.
"""

import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
import re
from pathlib import Path
import pysam

TOOLS = ('bcftools', 'rtgtools', 'vbt', 'survivor', 'jasmine')
STATES = ('consistent', 'violation', 'not_evaluable', 'unsupported')


def required() -> set[str]:
    ids = {
        'bytes:index',
        'bytes:vbt_native_summary',
        'vcf:vbt_original',
        'json:sv_exclusions',
    }
    for t in TOOLS:
        ids.update(
            (f'indexed:{t}', f'json:{t}.metrics', f'bytes:{t}.metrics', f'strata:{t}')
        )
    for role in ('mother', 'father', 'child'):
        ids.add(f'vcf:vbt_native_{role}')
        ids.add(f'vcf:sv_excluded_{role}')
    for t in ('survivor', 'jasmine'):
        ids.add(f'vcf:{t}_merged')
    for t in ('sm', 'sv'):
        ids.update(
            (
                f'bytes:{t}.summary.tsv',
                f'bytes:{t}.summary.md',
                f'json:{t}.summary.details',
            )
        )
    return ids


def sha(p: Path) -> str:
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


BCF_COMMAND = re.compile(r'^(##bcftools[A-Za-z0-9_]*Command=)(.*)$')
BCF_DATE = re.compile(
    r'; Date=(?:Mon|Tue|Wed|Thu|Fri|Sat|Sun) (?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec) [ 0-3][0-9] [0-2][0-9]:[0-5][0-9]:[0-6][0-9] [0-9]{4}$'
)


def command_line(line: str, pairs: list, side: int) -> str:
    match = BCF_COMMAND.fullmatch(line)
    if match is None:
        return line
    body = match[2]
    # NUL cannot occur in a valid VCF header; use it to distinguish canonical markers.
    body = BCF_DATE.sub(lambda _: '; Date=' + chr(0), body)
    for i, pair in sorted(enumerate(pairs), key=lambda item: -len(item[1][side])):
        prefix = pair[side]
        if (
            not Path(prefix).is_absolute()
            or prefix == '/'
            or str(Path(prefix)) != prefix
            or '..' in Path(prefix).parts
        ):
            raise ValueError(f'Invalid paired task directory: {prefix}')
        # Only match an entire argument prefix, never /work/foo-other or /other/work/foo.
        pattern = r'(?<![^\s=\x22\x27])' + re.escape(prefix) + r'(?=/|$|[\s\x22\x27;])'
        body = re.sub(pattern, lambda _: chr(0) + str(i) + chr(0), body)
    return match[1] + body


def compare_headers(a: pysam.VariantFile, b: pysam.VariantFile, pairs: list) -> list:
    result = []
    sides = [str(v.header).splitlines() for v in (a, b)]
    dates = [
        [line for line in side if line.startswith('##fileDate=')] for side in sides
    ]
    if dates[0] != dates[1]:
        result.append(dict(field='fileDate', left=dates[0], right=dates[1]))
    first, second = (
        [line for line in side if not line.startswith('##fileDate=')] for side in sides
    )
    for x, y in itertools.zip_longest(first, second):
        if x == y:
            continue
        if (
            x is None
            or y is None
            or command_line(x, pairs, 0) != command_line(y, pairs, 1)
        ):
            raise ValueError(f'VCF declaration/sample mismatch: {x!r} != {y!r}')
        result.append(dict(field='bcftools_command_provenance', left=x, right=y))
    return result


def signature(r: pysam.VariantRecord) -> bytes:
    # VCF-native rendering retains separator-by-separator phasing and symbolic END.
    # Also include typed INFO/FORMAT/QUAL: native %g rendering alone rounds floats.
    typed = (
        r.qual,
        tuple((k, r.info[k]) for k in r.info),
        tuple(tuple((k, s[k]) for k in r.format) for s in r.samples.values()),
    )
    return (str(r).rstrip('\n') + '\x00' + repr(typed) + '\n').encode()


def vcfs(
    left: Path,
    right: Path,
    indexed: bool,
    original: bool = False,
    workdir_pairs: list | None = None,
) -> dict:
    per = {}
    states = Counter()
    repeated = conflict = 0
    prev = None
    seen = {}
    number = 0
    with pysam.VariantFile(left) as a, pysam.VariantFile(right) as b:
        waivers = compare_headers(a, b, workdir_pairs or [])
        for number, (x, y) in enumerate(itertools.zip_longest(a, b), 1):
            if x is None or y is None:
                raise ValueError(f'VCF multiplicity at record {number}')
            key = (x.contig, x.pos)
            data = signature(x)
            if data != signature(y):
                raise ValueError(
                    f'VCF record {number} {key}:\n{str(x)[:4096]}!=\n{str(y)[:4096]}'
                )
            if x.contig not in per:
                per[x.contig] = [0, hashlib.sha256()]
            per[x.contig][0] += 1
            per[x.contig][1].update(data)
            if indexed:
                states[x.info['MC_STATUS']] += 1
            if original:
                if key != prev:
                    seen = {}
                    prev = key
                allele = (x.ref, x.alts)
                gts = tuple(s.get('GT') for s in x.samples.values())
                if allele in seen:
                    repeated += 1
                    conflict += seen[allele] != gts
                seen[allele] = gts
    if indexed:
        for path in (left, right):
            with pysam.VariantFile(path) as src:
                for chrom in src.header.contigs:
                    n = 0
                    h = hashlib.sha256()
                    for rec in src.fetch(chrom):
                        n += 1
                        h.update(signature(rec))
                    expected = per.get(chrom, [0, hashlib.sha256()])
                    if n != expected[0] or h.digest() != expected[1].digest():
                        raise ValueError(f'Index/scan mismatch {path}:{chrom}')
    return dict(
        header_waivers=waivers,
        records=number,
        contigs={c: v[0] for c, v in per.items()},
        states=states,
        duplicate_exact_keys=repeated,
        conflicting_gt_repetitions=conflict,
    )


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('config', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())
    left, right = cfg['left'], cfg['right']
    ids = set(left)
    if ids != set(right) or required() - ids:
        raise ValueError(
            f'Incomplete comparison manifest: {required() - ids}, symmetric difference {ids ^ set(right)}'
        )
    a.output.mkdir(parents=True, exist_ok=True)
    state = a.output / 'completed.json'
    done = json.loads(state.read_text()) if state.exists() else {}
    labels = []
    with Path(left['bytes:index']).open() as f:
        for s in f:
            if not s.startswith('L\t'):
                break
            labels.append(s.rstrip('\r\n')[2:])
    if len(labels) != 189 or len(set(labels)) != 189:
        raise ValueError('Expected 189 labels')
    for key in sorted(ids):
        mode, name = key.split(':', 1)
        x, y = Path(left[key]), Path(right[key])
        files = [x, y]
        if mode == 'indexed':
            for z in (x, y):
                ix = [
                    q for ext in ('.csi', '.tbi') if (q := Path(str(z) + ext)).is_file()
                ]
                if not ix:
                    raise ValueError(f'Missing index: {z}')
                files.extend(ix)
        identity = {str(z.resolve()): sha(z) for z in files}
        identity['audit_code'] = sha(Path(__file__))
        identity['workdir_pairs'] = cfg.get('workdir_pairs', [])
        if key in done and done[key]['identity'] == identity:
            continue
        if mode in ('indexed', 'vcf'):
            result = vcfs(
                x,
                y,
                mode == 'indexed',
                name == 'vbt_original',
                cfg.get('workdir_pairs', []),
            )
        elif mode == 'json':
            if json.loads(x.read_text()) != json.loads(y.read_text()):
                raise ValueError(f'JSON mismatch {key}')
            result = {}
        elif mode in ('bytes', 'strata'):
            if identity[str(x.resolve())] != identity[str(y.resolve())]:
                raise ValueError(f'Byte mismatch {key}')
            if mode == 'strata':
                with x.open() as f:
                    if [
                        r['stratum'] for r in csv.DictReader(f, delimiter='\t')
                    ] != labels:
                        raise ValueError(f'Manifest order {key}')
            result = {}
        else:
            raise ValueError(f'Unknown comparison type {mode}')
        done[key] = dict(identity=identity, result=result)
        tmp = state.with_suffix('.partial')
        tmp.write_text(json.dumps(done, indent=2))
        tmp.replace(state)
    (a.output / 'header-waivers.json').write_text(
        json.dumps(
            {
                k: done[k]['result']['header_waivers']
                for k in sorted(ids)
                if done[k]['result'].get('header_waivers')
            },
            indent=2,
        )
    )
    for t in TOOLS:
        m = json.loads(Path(left[f'json:{t}.metrics']).read_text())
        counts = Counter(done[f'indexed:{t}']['result']['states'])
        if t == 'vbt':
            totals = Counter()
            for role in ('mother', 'father', 'child'):
                native = Counter()
                with pysam.VariantFile(left[f'vcf:vbt_native_{role}']) as src:
                    for r in src:
                        state = (
                            r.info.get('XY_STATUS')
                            if all(
                                r.info.get(k) is not None
                                for k in ('XY_STATUS', 'XY_REASON', 'XY_REGION')
                            )
                            else 'not_evaluable'
                        )
                        native[state] += 1
                if native != Counter(m['native_source_counts'][role]):
                    raise ValueError(f'Native role count {role}')
                if role == 'child':
                    counts.update(native)
        if (
            counts != Counter({s: m[s] for s in STATES})
            or sum(counts.values()) != m['total']
        ):
            raise ValueError(f'Metrics reconciliation {t}')
    print(
        f'PASS: {len(ids)} artifact pairs including five indexed round trips, native role and status reconciliation'
    )


if __name__ == '__main__':
    main()
