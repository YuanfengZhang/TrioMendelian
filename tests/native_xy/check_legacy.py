"""Compare unchanged bcftools CLI outputs against the fixed upstream plugin."""
import argparse
import json
import os
from pathlib import Path
import subprocess


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', required=True)
    parser.add_argument('--baseline-plugins', required=True)
    parser.add_argument('--modified-plugins', required=True)
    parser.add_argument('--fixtures', type=Path, required=True)
    args = parser.parse_args()
    results: list[dict[str, object]] = []
    for directory in sorted(args.fixtures.iterdir()):
        if not directory.is_dir():
            continue
        for mode in ('a', 'c'):
            outputs: list[tuple[int, str, str]] = []
            for plugin in (args.baseline_plugins, args.modified_plugins):
                command = [args.binary, '+mendelian2', str(directory / 'trio.vcf'),
                           '-p', 'child,father,mother', '--rules', 'GRCh38', '-m', mode]
                completed = subprocess.run(command, capture_output=True, text=True,
                                           env=os.environ | {'BCFTOOLS_PLUGINS': plugin, 'TMPDIR': str(directory)})
                # Provenance command-line headers differ only by plugin implementation.
                stdout = '\n'.join(line for line in completed.stdout.splitlines()
                                   if not line.startswith('##bcftools_'))
                label = 'baseline' if plugin == args.baseline_plugins else 'modified'
                (directory / f'legacy_{label}_{mode}.stdout').write_text(completed.stdout)
                (directory / f'legacy_{label}_{mode}.stderr').write_text(completed.stderr)
                stderr = '\n'.join(line for line in completed.stderr.splitlines()
                                   if not line.startswith('WARNING: bcftools version mismatch ..'))
                outputs.append((completed.returncode, stdout, stderr))
            results.append({'case': directory.name, 'mode': mode,
                            'equal': outputs[0] == outputs[1],
                            'both_success': outputs[0][0] == outputs[1][0] == 0})
    print(json.dumps(results, indent=2))
    return int(not results or any(not row['equal'] or not row['both_success'] for row in results))


if __name__ == '__main__':
    raise SystemExit(main())
