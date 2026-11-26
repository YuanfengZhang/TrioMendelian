"""Keep summary row order independent of task arrival order."""

from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]


class SummaryOrderTests(unittest.TestCase):
    def test_tool_sorting(self) -> None:
        scratch: Path = ROOT / '.work/tmp'
        scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as directory:
            folder: Path = Path(directory)
            for index, tool in enumerate(['vbt', 'rtgtools', 'bcftools']):
                target: Path = folder / f'metrics{index}'
                target.mkdir()
                data: dict = {
                    'tool': tool,
                    'consistent': 1,
                    'violation': 0,
                    'not_evaluable': 0,
                    'unsupported': 0,
                    'consistency_rate': 1.0,
                }
                (target / 'metrics.json').write_text(json.dumps(data))
            subprocess.run([sys.executable, str(ROOT / 'bin/summarize.py')], cwd=folder, check=True)
            tools: list[str] = [
                line.split('\t')[0]
                for line in (folder / 'summary.tsv').read_text().splitlines()[1:]
            ]
            self.assertEqual(tools, ['bcftools', 'rtgtools', 'vbt'])


if __name__ == '__main__':
    unittest.main()
