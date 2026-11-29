"""Run literal XY oracle cases against an explicitly supplied native argv template.

Usage: python run_native.py --adapter adapter.json --work-dir PROJECT/.local/validation/NAME
Adapter JSON: {"tool": "bcftools|rtg|vbt", "argv": ["/absolute/binary", ...],
"output": "{work}/result.vcf", "env": {"BCFTOOLS_PLUGINS": "/absolute/plugins"}}
Available argv placeholders: work, trio, mother, father, child, ped, reference,
par_dir, sex. A standalone {masked_flag} expands to zero or one argument.
No shell, stubs, production oracle imports, or automatic pass on missing output.
Tool-specific preparation (such as RTG SDF creation) remains explicit and external.
"""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess

from oracle_cases import CASES, Case

ROOT = Path(__file__).resolve().parents[2]


def fixture(directory: Path, case: Case) -> dict[str, str]:
    directory.mkdir(parents=True, exist_ok=False)
    bed = directory / 'par'
    bed.mkdir()
    for chrom in ('X', 'Y'):
        (bed / f'chr{chrom}_PAR.bed').write_text(f'{chrom}\t10\t100\n{chrom}\t900\t1000\n')
        (bed / f'chr{chrom}_nonPAR.bed').write_text(f'{chrom}\t200\t800\n')
    reference = directory / 'reference.fa'
    reference.write_text('>X\n' + 'A' * 1100 + '\n>Y\n' + 'A' * 1100 + '\n')
    Path(str(reference) + '.fai').write_text('X\t1100\t3\t1100\t1101\nY\t1100\t1107\t1100\t1101\n')
    header = ('##fileformat=VCFv4.2\n##contig=<ID=X,length=1100>\n'
              '##contig=<ID=Y,length=1100>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    locus = f'{case.chrom}\t{case.pos}\t{case.name}\t{case.ref}\t{case.alt}\t.\tPASS\t.\tGT\t'
    members = {'mother': case.mother, 'father': case.father, 'child': case.child}
    for member, gt in members.items():
        (directory / f'{member}.vcf').write_text(header + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + member + '\n' + locus + gt + '\n')
    (directory / 'trio.vcf').write_text(header + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n' + locus + '\t'.join(members.values()) + '\n')
    sex = {'male': '1', 'female': '2', 'unknown': '0'}[case.sex]
    (directory / 'trio.ped').write_text(f'F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother {sex} 0\n')
    return dict(work=str(directory), trio=str(directory / 'trio.vcf'),
                **{member: str(directory / f'{member}.vcf') for member in members},
                ped=str(directory / 'trio.ped'), reference=str(reference),
                par_dir=str(bed), sex=case.sex)


def check_output(path: Path, case: Case) -> None:
    opener = gzip.open if path.suffix == '.gz' else open
    records: list[list[str]] = []
    samples: list[str] = []
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                samples = line.rstrip().split('\t')[9:]
            elif not line.startswith('#'):
                records.append(line.rstrip().split('\t'))
    if len(records) != 1:
        raise AssertionError(f'Expected one sitewise record, observed {len(records)}; event suites are separate')
    record = records[0]
    info = dict(item.split('=', 1) for item in record[7].split(';') if '=' in item)
    for key, expected in [('XY_STATUS', case.status), ('XY_REASON', case.reason), ('XY_REGION', case.region)]:
        if info.get(key) != expected:
            raise AssertionError(f'{key}: expected {expected!r}, observed {info.get(key)!r}')
    gt_index = record[8].split(':').index('GT')
    for member in ('mother', 'father', 'child'):
        if member not in samples:
            raise AssertionError(f'Missing original sample {member!r}')
        actual = record[9 + samples.index(member)].split(':')[gt_index]
        if actual != getattr(case, member):
            raise AssertionError(f'Original {member} GT changed: {actual!r}')


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adapter', type=Path, required=True)
    parser.add_argument('--work-dir', type=Path, required=True)
    args = parser.parse_args()
    work = args.work_dir.resolve()
    work.relative_to(ROOT / '.local' / 'validation')
    if subprocess.run(['git', 'check-ignore', '-q', str(work)], cwd=ROOT).returncode:
        raise ValueError('Scratch directory must be ignored')
    tracked = subprocess.check_output(['git', 'ls-files', '.local'], cwd=ROOT, text=True)
    if tracked.strip():
        raise ValueError('.local contains tracked files')
    adapter = json.loads(args.adapter.read_text())
    binary = Path(adapter['argv'][0])
    if not binary.is_absolute() or not os.access(binary, os.X_OK):
        raise ValueError('Supply an absolute executable native binary path')
    work.mkdir(parents=True, exist_ok=False)
    results: list[dict[str, str]] = []
    for case in CASES:
        context = fixture(work / case.name, case)
        argv: list[str] = []
        for arg in adapter['argv']:
            if arg == '{masked_flag}':
                if case.masked:
                    argv.append('--ypar-masked')
            else:
                argv.append(arg.format_map(context))
        directory = Path(context['work'])
        env = os.environ | adapter.get('env', {}) | {'TMPDIR': str(directory)}
        completed = subprocess.run(argv, cwd=directory, env=env, capture_output=True, text=True)
        (directory / 'stdout.log').write_text(completed.stdout)
        (directory / 'stderr.log').write_text(completed.stderr)
        (directory / 'argv.json').write_text(json.dumps(argv, indent=2) + '\n')
        try:
            if completed.returncode:
                raise AssertionError(f'Native exit {completed.returncode}')
            check_output(Path(adapter['output'].format_map(context)), case)
            results.append({'case': case.name, 'result': 'pass'})
        except (AssertionError, OSError, ValueError, IndexError) as error:
            results.append({'case': case.name, 'result': 'fail', 'error': str(error)})
    (work / 'results.json').write_text(json.dumps({'tool': adapter['tool'], 'binary': str(binary), 'cases': results}, indent=2) + '\n')
    print(json.dumps(results, indent=2))
    return int(any(result['result'] != 'pass' for result in results))


if __name__ == '__main__':
    raise SystemExit(main())
