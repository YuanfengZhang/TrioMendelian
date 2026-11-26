"""Require complete, unmodified GIAB v3.3 fixtures in CI and local runs."""

import gzip
import hashlib
import json
import os
from pathlib import Path
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]


class GiabFixtureTests(unittest.TestCase):
    def test_complete_real_fixtures(self) -> None:
        directory: Path = Path(os.environ.get('GIAB_XY_DIR', str(ROOT / 'tests/data/giab_xy')))
        manifest: dict = json.loads((ROOT / 'tests/data/giab_xy/checksums.json').read_text())
        expected: set[str] = {
            f'GRCh38_chr{chrom}_{region}.bed.gz'
            for chrom in ('X', 'Y') for region in ('PAR', 'nonPAR')
        }
        self.assertEqual(set(manifest), expected)
        for name in sorted(expected):
            with self.subTest(name=name):
                raw: bytes = (directory / name).read_bytes()
                self.assertEqual(hashlib.sha256(raw).hexdigest(), manifest[name]['sha256'])
                content: bytes = gzip.decompress(raw)
                self.assertEqual(
                    hashlib.sha256(content).hexdigest(), manifest[name]['content_sha256']
                )
                rows: list[str] = content.decode('ascii').splitlines()
                self.assertTrue(rows)
                previous_end: int = -1
                for row in rows:
                    chrom, start_text, end_text = row.split('\t')
                    start, end = int(start_text), int(end_text)
                    self.assertEqual(chrom, 'chrX' if '_chrX_' in name else 'chrY')
                    self.assertGreaterEqual(start, previous_end)
                    self.assertGreater(end, start)
                    previous_end = end


if __name__ == '__main__':
    unittest.main(verbosity=2)
