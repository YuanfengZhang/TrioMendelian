import gzip
import os
from pathlib import Path
import random
import resource
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


def low_fds() -> None:
    resource.setrlimit(resource.RLIMIT_NOFILE, (16, 16))


class PrepareTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.build = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.build.cleanup)
        root = Path(cls.build.name)
        subprocess.run(['cc', '-std=c11', '-O2', '-Wall', '-Wextra', '-Werror',
                        ROOT / 'tools/stratify-prepare/prepare.c', '-o', root / 'stratify-prepare-sort'], check=True)
        cls.env = dict(os.environ, PATH=f'{root}:{os.environ["PATH"]}', STRATIFY_CHUNK_BYTES='128')

    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        shutil.copyfile(ROOT / 'bin/stratify_prepare.py', self.root / 'staged.py')

    def invoke(self, beds: list[str]) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, '-I', 'staged.py', 'manifest', 'index', *beds],
                              cwd=self.root, env=self.env, capture_output=True, preexec_fn=low_fds)

    def test_multilevel_merge(self) -> None:
        labels = ['first', 'empty', '末']
        beds = ['1', '2', '3']
        (self.root / 'manifest').write_text(''.join(f'{x}\tunused\n' for x in labels))
        expected = []
        for i, bed in enumerate(beds):
            rows = []
            if i != 1:
                for chrom in ['chr10', 'chr2', 'é', 'A\x00B']:
                    for start in range(0, 200, 10):
                        rows.extend([(chrom, start + 2, start + 4), (chrom, start, start + 2),
                                     (chrom, start, start + 1)])
                        expected.append((chrom, start, start + 4, i))
                rows.append(('Z', 2**63 - 2, 2**63 - 1))
                expected.append((*rows[-1], i))
            random.Random(i).shuffle(rows)
            data = ('# ignored\r\n \n' + ''.join(f'{c}\t{a:03}\t{b}\textra\r\n' for c, a, b in rows)).encode()
            (self.root / bed).write_bytes(gzip.compress(data) if i == 0 else data)
        (self.root / 'sentinel').write_bytes(b'unchanged')
        (self.root / '0-0-0').symlink_to('sentinel')
        res = self.invoke(beds)
        self.assertEqual(res.returncode, 0, res.stderr)
        want = ''.join(f'L\t{x}\n' for x in labels) + ''.join(
            f'I\t{c}\t{a}\t{b}\t{i}\n' for c, a, b, i in sorted(expected))
        self.assertEqual((self.root / 'index').read_bytes(), want.encode())
        self.assertEqual((self.root / 'sentinel').read_bytes(), b'unchanged')

    def test_failure_is_atomic(self) -> None:
        valid = b'a\t0\t1\n'
        cases = [('x\ts\n', [valid + tail]) for tail in (
            b'a\t1\t1', b'a\t2\t1', b'a\t-1\t2', b'a\t0\t9223372036854775808',
            b'a\t+1\t2', b' \t1\t2', b'a\t1', b'#\xff')]
        cases += [('x\ts\n', [gzip.compress(valid)[:-3]]), ('', []), ('x\ts\n', []),
                  ('x\ts\n', [valid, valid]), ('x\ts\nx\tt\n', [valid, valid]),
                  (' \ts\n', [valid]), ('x\t \n', [valid]), ('x\ts\textra\n', [valid])]
        for manifest, contents in cases:
            with self.subTest(manifest=manifest, contents=contents):
                (self.root / 'index').write_bytes(b'old')
                (self.root / 'manifest').write_text(manifest)
                beds = [str(i) for i in range(len(contents))]
                for bed, data in zip(beds, contents):
                    (self.root / bed).write_bytes(data)
                before = set(self.root.iterdir())
                self.assertNotEqual(self.invoke(beds).returncode, 0)
                self.assertEqual((self.root / 'index').read_bytes(), b'old')
                self.assertEqual(before, set(self.root.iterdir()))
