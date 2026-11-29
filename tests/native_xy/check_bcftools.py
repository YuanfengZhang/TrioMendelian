"""Extended independent bcftools CLI/resource/count checks using real executable."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess

from oracle_cases import CASES
from run_native import ROOT, fixture


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adapter', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--invalid-fixtures',type=Path,required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.relative_to(ROOT / '.local' / 'validation')
    if subprocess.run(['git', 'check-ignore', '-q', str(root)], cwd=ROOT).returncode:
        raise ValueError('Output must be ignored')
    if subprocess.check_output(['git', 'ls-files', '.local'], cwd=ROOT, text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True, exist_ok=False)
    adapter = json.loads(args.adapter.read_text())
    binary = adapter['argv'][0]
    env = os.environ | adapter.get('env', {}) | {'TMPDIR': str(root)}
    results: list[dict[str, object]] = []

    def invoke(name: str, argv: list[str], valid: bool = True, expected: str = '') -> str:
        completed = subprocess.run([binary, '+mendelian2', *argv], cwd=root, env=env, capture_output=True, text=True)
        (root / f'{name}.stdout').write_text(completed.stdout)
        (root / f'{name}.stderr').write_text(completed.stderr)
        (root / f'{name}.argv.json').write_text(json.dumps([binary, '+mendelian2', *argv]))
        ok = (completed.returncode == 0) if valid else (completed.returncode != 0)
        if expected:
            ok = ok and expected in completed.stdout
        results.append({'name': name, 'pass': ok, 'exit': completed.returncode})
        return completed.stdout

    base = fixture(root / 'base', CASES[0])
    cli = args.invalid_fixtures
    common = [base['trio'], '-p', 'child,father,mother']
    policy = ['--child-sex', 'male', '--par-dir', base['par_dir']]
    invoke('reject_false', common + policy + ['--ypar-masked=false'], False)
    invoke('masked_no_bed', common + ['--child-sex', 'male', '--ypar-masked'], False)
    for name in ('missing', 'incomplete_bed', 'duplicate_bed', 'overlap_bed', 'invalid_bed'):
        invoke(name, common + ['--child-sex', 'male', '--par-dir', str(cli / name)], False)
    invoke('ped_sex_conflict', [base['trio'], '-P', str(cli / 'male_child.ped'), '--child-sex', 'female', '--par-dir', base['par_dir']], False)
    invoke('mixed_sex', [str(cli / 'mixed_sex.vcf'), '-P', str(cli / 'mixed_sex.ped'), *policy], False)
    invoke('incompatible_header', [str(cli / 'old_xy_header.vcf'), '-p', 'child,father,mother', *policy], False)
    invoke('legacy_no_new_options', common + ['--rules', 'GRCh38', '-m', 'a'])
    invoke('missing_resources_excludes_xy', common + ['--child-sex', 'male', '-m', 'a'], expected='missing_region_resources')
    bed = Path(base['par_dir'])
    for source in list(bed.iterdir()):
        with gzip.open(str(source) + '.gz', 'wb') as handle:
            handle.write(source.read_bytes())
        source.unlink()
    invoke('gzip_bed', common + policy + ['-m', 'a'], expected='XY_STATUS=consistent')
    # Fragmentation must not invent numbered PAR labels.
    par = bed / 'chrX_PAR.bed.gz'
    with gzip.open(par, 'wt') as handle:
        handle.write('X\t10\t50\nX\t60\t100\nX\t900\t1000\n')
    par_case = fixture(root / 'par_case', CASES[28])
    par_common = [par_case['trio'], '-p', 'child,father,mother', '--child-sex', 'male', '--par-dir', str(bed), '--ypar-masked', '-m', 'a']
    invoke('fragment_generic_par', par_common, expected='XY_REGION=X_PAR;')
    (bed / 'par_regions.tsv').write_text('chrom\tstart\tend\tregion\nX\t10\t100\tPAR1\nX\t900\t1000\tPAR2\nY\t10\t100\tPAR1\nY\t900\t1000\tPAR2\n')
    invoke('manifest_par1', par_common, expected='XY_REGION=X_PAR1;')
    # Count N/E is derived solely from the literal independent oracle.
    for case in CASES:
        context = fixture(root / ('count_' + case.name), case)
        command = [context['trio'], '-p', 'child,father,mother', '--child-sex', case.sex, '--par-dir', context['par_dir'], '-m', 'c']
        if case.masked:
            command.append('--ypar-masked')
        text = invoke('count_' + case.name, command)
        rows = [line.split('\t') for line in text.splitlines() if line.startswith('XY_REGION\t')]
        data = [row for row in rows if len(row) >= 5 and row[2].isdigit()]
        n = sum(int(row[2]) for row in data)
        e = sum(int(row[3]) for row in data)
        expected_n = int(case.status in ('consistent', 'violation'))
        expected_e = int(case.status == 'violation')
        ok = bool(data) and (n, e) == (expected_n, expected_e)
        if not expected_n:
            ok = ok and all(row[4] == 'NA' for row in data if row[2] == '0')
        results.append({'name': 'count_oracle_' + case.name, 'pass': ok, 'observed': [n, e], 'expected': [expected_n, expected_e]})
    (root / 'results.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps([row for row in results if not row['pass']], indent=2))
    return int(any(not row['pass'] for row in results))


if __name__ == '__main__':
    raise SystemExit(main())
