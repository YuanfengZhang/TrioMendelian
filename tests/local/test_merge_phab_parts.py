import gzip
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]


class MergePhabPartsTest(unittest.TestCase):
    def test_recurring_contig_reverse_position_and_duplicate(self) -> None:
        header: bytes = (
            b'##fileformat=VCFv4.2\n##contig=<ID=chr2>\n##contig=<ID=chr10>\n'
            b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            b'##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
        )
        rows: list[bytes] = [
            f'{chrom}\t{pos}\t{id_}\tA\tC\t.\tPASS\tDP=7\tGT\t.|1\t0/1\t./.\n'.encode()
            for chrom, pos, id_ in [
                ('chr2', 8, 'a'),
                ('chr10', 4, 'b'),
                ('chr2', 3, 'c'),
                ('chr2', 8, 'd'),
            ]
        ]
        with TemporaryDirectory(dir=ROOT) as work:
            path = Path(work)
            for i, data in enumerate(([rows[0], rows[1]], [rows[2], rows[0], rows[3]])):
                with pysam.BGZFile(str(path / f'part{i}.gz'), 'wb') as stream:
                    stream.write(header + b''.join(data))
            output = path / 'merged.vcf.gz'
            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / 'bin/merge_phab_parts.py'),
                    str(path / 'part*.gz'),
                    str(output),
                ],
                check=True,
                capture_output=True,
            )
            expected = [rows[i] for i in (2, 0, 0, 3, 1)]
            with gzip.open(output, 'rb') as stream:
                self.assertEqual(stream.read(), header + b''.join(expected))
            with pysam.TabixFile(str(output)) as index:
                self.assertEqual(
                    list(index.fetch('chr2', 7, 8)), [r.decode().rstrip() for r in expected[1:4]]
                )

    def test_270_bed_chunks_keep_order_and_unambiguous_extension(self) -> None:
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            'splitter', ROOT / 'bin/split_phab_regions.py'
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with TemporaryDirectory(dir=ROOT) as work:
            path = Path(work)
            content = b''.join(f'chr1\t{i * 1000}\t{i * 1000 + 1}\n'.encode() for i in range(27000))
            bed = path / 'input.bed'
            bed.write_bytes(content)
            module.split_regions(bed, path)
            parts = sorted(path.glob('phab-part.*.bed'))
            self.assertEqual(len(parts), 270)
            self.assertEqual(b''.join(p.read_bytes() for p in parts), content)
            self.assertEqual(parts[181].name, 'phab-part.00000181.bed')
            bed.write_text('chr1\t0\t10\n' * 101 + 'chr1\t10\t20\nchr2\t0\t5\n')
            module.split_regions(bed, path, '--buffer=0')
            import json

            manifest = json.loads((path / 'phab-chunks.json').read_text())
            self.assertEqual(manifest['chunks'][0]['components'], 3)
            self.assertEqual(manifest['chunks'][0]['rows'], 103)
            module.split_regions(bed, path, '--buffer 1')
            manifest = json.loads((path / 'phab-chunks.json').read_text())
            self.assertEqual(manifest['chunks'][0]['components'], 2)
            with self.assertRaises(ValueError):
                module.split_regions(bed, path, '--b 1')
            with self.assertRaises(ValueError):
                module.split_regions(bed, path, '--buffer 0 --buffer=1')
            bed.write_bytes(b'')
            module.split_regions(bed, path)
            self.assertEqual(json.loads((path / 'phab-chunks.json').read_text())['chunks'], [])
