"""Independent real RTG execution, including explicit per-fixture SDF creation."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from oracle_cases import CASES
from run_native import ROOT, check_output, fixture


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--java', default='/usr/bin/java')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.relative_to(ROOT / '.local/validation')
    if subprocess.run(['git', 'check-ignore', '-q', str(root)], cwd=ROOT).returncode:
        raise ValueError('Output must be ignored')
    if subprocess.check_output(['git', 'ls-files', '.local'], cwd=ROOT, text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True, exist_ok=False)
    results: list[dict[str, str]] = []
    for case in CASES:
        context = fixture(root / case.name, case)
        directory = Path(context['work'])
        env = os.environ | {'TMPDIR': str(directory)}
        prefix = [args.java, '-Djava.io.tmpdir=' + str(directory), '-jar', str(args.jar)]
        commands = [prefix + ['format', '-o', str(directory / 'sdf'), context['reference']],
                    prefix + ['mendelian', '-i', context['trio'], '-t', str(directory / 'sdf'),
                              '--pedigree', context['ped'], '--child-sex', case.sex, '--par-dir',
                              context['par_dir'], '--no-gzip', '-o', str(directory / 'result.vcf')]
                    + (['--ypar-masked'] if case.masked else [])]
        (directory / 'argv.json').write_text(json.dumps(commands, indent=2))
        try:
            for index, argv in enumerate(commands):
                completed = subprocess.run(argv, cwd=directory, env=env, capture_output=True, text=True)
                (directory / f'{index}.stdout').write_text(completed.stdout)
                (directory / f'{index}.stderr').write_text(completed.stderr)
                if completed.returncode:
                    raise AssertionError(f'Step {index} native exit {completed.returncode}')
            check_output(directory / 'result.vcf', case)
            results.append({'case': case.name, 'result': 'pass'})
        except (AssertionError, OSError, ValueError, IndexError) as error:
            results.append({'case': case.name, 'result': 'fail', 'error': str(error)})
    (root / 'results.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps([item for item in results if item['result'] != 'pass'], indent=2))
    return int(any(item['result'] != 'pass' for item in results))


if __name__ == '__main__':
    raise SystemExit(main())
