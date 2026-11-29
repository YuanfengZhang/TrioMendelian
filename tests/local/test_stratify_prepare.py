import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


class PrepareTests(unittest.TestCase):
    def test_index_order_and_union(self) -> None:
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            (root / 'manifest').write_text('first\ta.bed\nempty\tb.bed\n')
            (root / '1').write_bytes(gzip.compress(b'Z\t5\t10\nA\t2\t6\nZ\t0\t5\nZ\t3\t7\n'))
            (root / '2').touch()
            subprocess.run([sys.executable, ROOT / 'bin/stratify_prepare.py', 'manifest', 'index', '1', '2'], cwd=root, check=True)
            self.assertEqual((root / 'index').read_text(), 'L\tfirst\nL\tempty\nI\tA\t2\t6\t0\nI\tZ\t0\t10\t0\n')
