import sys
import importlib.util
import json
from pathlib import Path
import tempfile
import types
import unittest
import os
import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
spec = importlib.util.spec_from_file_location('utils_contract', ROOT / 'bin/trio_utils.py')
utils = importlib.util.module_from_spec(spec)
spec.loader.exec_module(utils)


class VcfContractTests(unittest.TestCase):
    def test_zero_denominator_and_missing_preserved(self) -> None:
        scratch = ROOT / '.work/unit'
        scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as directory:
            old = Path.cwd()
            try:
                os.chdir(directory)
                header = pysam.VariantHeader()
                header.contigs.add('chr1', length=100)
                header.formats.add('GT', 1, 'String', 'Genotype')
                for role in utils.ROLES:
                    header.add_sample(role)
                with pysam.VariantFile('input.vcf', 'w', header=header) as out:
                    rec = out.new_record(contig='chr1', start=9, alleles=('A', 'C'))
                    for role, gt in zip(utils.ROLES, [(0, 1), (None, None), (0, 1)]):
                        rec.samples[role]['GT'] = gt
                    out.write(rec)
                utils.evaluate(
                    types.SimpleNamespace(
                        input='input.vcf',
                        output='result.vcf.gz',
                        tool='python',
                        sex='female',
                        original=None,
                    )
                )
                report = json.loads(Path('metrics.json').read_text())
                self.assertIsNone(report['consistency_rate'])
                self.assertEqual(report['not_evaluable'], 1)
                with pysam.VariantFile('result.vcf.gz') as vf:
                    rec = next(vf)
                    self.assertEqual(rec.samples['father']['GT'], (None, None))
                    self.assertEqual(rec.info['MC_STATUS'], 'not_evaluable')
                self.assertTrue(Path('result.vcf.gz.tbi').exists())
            finally:
                os.chdir(old)

    def test_all_states_sum_to_total(self) -> None:
        # Check known answers only when local container acceptance artifacts exist.
        files = list((ROOT / '.work/image-tests').glob('*/evaluated/*/metrics.json'))
        if not files:
            self.skipTest('Run scripts/test_images.sh first')
        for path in files:
            report = json.loads(path.read_text())
            self.assertEqual(sum(report[s] for s in utils.STATES), report['total'])
            self.assertEqual(report['consistent'], 1)
            self.assertEqual(report['violation'], 1)
            self.assertEqual(report['not_evaluable'], 3)


if __name__ == '__main__':
    unittest.main()
