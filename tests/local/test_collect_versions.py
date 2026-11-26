"""Check deterministic provenance aggregation and conflicting records."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]


class CollectVersionsTests(unittest.TestCase):
    def test_sorted_deduplicated_yaml(self) -> None:
        scratch: Path = ROOT / '.work/tmp'
        scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as directory:
            paths: list[Path] = []
            for index, key in enumerate(['PREPARE:mother', 'ANNOTATE:vbt', 'PREPARE:mother']):
                path: Path = Path(directory) / f'{index}.yml'
                path.write_text(f'"{key}":\n  tool: test\n  version: "1"\n  container: "image:1"\n')
                paths.append(path)
            result = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / 'bin/collect_versions.py'),
                    '--nextflow',
                    '26.10.0',
                    '--pipeline',
                    '1.0',
                    *map(str, paths),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            parsed: dict = yaml.safe_load(result.stdout)
            self.assertEqual(
                list(parsed), ['nextflow', 'pipeline', 'ANNOTATE:vbt', 'PREPARE:mother']
            )
            self.assertEqual(result.stdout.count('"PREPARE:mother":'), 1)
            paths[2].write_text(paths[2].read_text().replace('version: "1"', 'version: "2"'))
            conflict = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / 'bin/collect_versions.py'),
                    '--nextflow',
                    '26.10.0',
                    '--pipeline',
                    '1.0',
                    *map(str, paths),
                ],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(conflict.returncode, 0)
            self.assertIn('Conflicting version records', conflict.stderr)


if __name__ == '__main__':
    unittest.main()
