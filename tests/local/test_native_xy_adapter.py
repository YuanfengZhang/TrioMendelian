"""Synthetic annotation interface tests; these are not native acceptance evidence."""
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from trio_utils import native_status
from xy_inheritance import XYRegions, xy_status


class NativeAdapterTests(unittest.TestCase):
    def record(self, **info: str) -> SimpleNamespace:
        return SimpleNamespace(info=info, contig='chrX', pos=10)

    def test_missing_native_fields(self) -> None:
        for fields in ({}, {'MERR': 0}, {'XY_STATUS': 'consistent'}, {'MCV': False}):
            self.assertEqual(native_status(self.record(**fields))[:2],
                             ('not_evaluable', 'native_annotation_absent'))

    def test_native_conclusion_is_consumed(self) -> None:
        rec = self.record(XY_STATUS='violation', XY_REASON='mendelian_violation', XY_REGION='X_nonPAR')
        self.assertEqual(native_status(rec), ('violation', 'mendelian_violation', 'X_nonPAR'))

    def test_contradictory_status_fails(self) -> None:
        with self.assertRaises(ValueError):
            native_status(self.record(XY_STATUS='consistent', XY_REASON='required_gt_missing', XY_REGION='X_PAR'))

    def test_chm13_and_required_nonref(self) -> None:
        directory = ROOT / 'tests/data/chm13_xy'
        regions = XYRegions([str(p) for p in sorted(directory.glob('*.bed.gz'))] +
                            [str(directory / 'par_regions.tsv')])
        rec = SimpleNamespace(contig='chrX', start=153925834, stop=153925835, ref='A', alts=('C',))
        self.assertEqual(regions.classify(rec), 'X_PAR2')
        rec.start, rec.stop = 3000000, 3000001
        self.assertEqual(xy_status(rec, [(0, 0), (1,), (0,)], 'male', regions)[1], 'all_required_reference')
        self.assertEqual(xy_status(rec, [(0, 1), (None,), (1,)], 'male', regions)[0], 'consistent')

    def test_unknown_precedence(self) -> None:
        self.assertEqual(xy_status(SimpleNamespace(contig='X'), [], 'unknown', XYRegions([]))[1],
                         'unknown_child_sex')

class NativeOutputTests(unittest.TestCase):
    def test_vbt_source_counts_and_summary_reconciliation(self) -> None:
        import json
        import os
        import tempfile
        import pysam
        from trio_utils import evaluate
        scratch = ROOT / '.local/validation/unit'
        scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as temporary:
            directory = Path(temporary)
            header = pysam.VariantHeader()
            header.contigs.add('chrX', length=2000)
            header.formats.add('GT', 1, 'String', 'GT')
            for name in ['XY_STATUS', 'XY_REASON', 'XY_REGION', 'XY_SOURCE_ID']:
                header.info.add(name, 1, 'String', name)
            for role in ['mother', 'father', 'child']:
                header.add_sample(role)
            legacy = directory / 'legacy.vcf'
            with pysam.VariantFile(legacy, 'w', header=header):
                pass
            native = directory / 'native'
            native.mkdir()
            rows = ['source\tregion\tstatus\treason\trecords\n']
            for role in ['mother', 'father', 'child']:
                with pysam.VariantFile(native / f'test_{role}_xy.vcf', 'w', header=header) as out:
                    rec = out.new_record(contig='chrX', start=200, alleles=('A', 'C'))
                    rec.info['XY_STATUS'] = 'consistent'
                    rec.info['XY_REASON'] = 'pass'
                    rec.info['XY_REGION'] = 'X_nonPAR'
                    rec.info['XY_SOURCE_ID'] = f'{role}:2'
                    out.write(rec)
                rows.append(f'{role}\tX_nonPAR\tconsistent\tpass\t1\n')
            summary = native / 'test_xy_summary.tsv'
            summary.write_text(''.join(rows))
            args = SimpleNamespace(input=str(legacy), output='out.vcf.gz', tool='vbt',
                                   sex='male', original=None, par_beds=[], ypar_masked=False,
                                   native_xy_dir=str(native))
            old = Path.cwd()
            try:
                os.chdir(directory)
                evaluate(args)
                metrics = json.loads(Path('metrics.json').read_text())
                self.assertEqual(metrics['total'], 1)
                self.assertEqual(metrics['consistent'], 1)
                self.assertEqual(metrics['native_source_counts'],
                                 {role: {'consistent': 1} for role in ['mother', 'father', 'child']})
                summary.write_text(''.join(rows).replace('pass\t1', 'pass\t2'))
                with self.assertRaisesRegex(ValueError, 'counts differ'):
                    evaluate(args)
            finally:
                os.chdir(old)

    def test_xy_native_fields_and_original_gt_survive(self) -> None:
        import json
        import os
        import tempfile
        import pysam
        from trio_utils import evaluate
        scratch = ROOT / '.local/validation/unit'
        scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as temporary:
            directory = Path(temporary)
            header = pysam.VariantHeader()
            header.contigs.add('chrX', length=2000)
            header.formats.add('GT', 1, 'String', 'GT')
            for name in ['XY_STATUS', 'XY_REASON', 'XY_REGION']:
                header.info.add(name, 1, 'String', name)
            for role in ['mother', 'father', 'child']:
                header.add_sample(role)
            source = directory / 'input.vcf'
            with pysam.VariantFile(source, 'w', header=header) as out:
                record = out.new_record(contig='chrX', start=200, alleles=('A', 'C'))
                # Contradicts a sitewise judgement: native annotation must still win.
                for role in header.samples:
                    record.samples[role]['GT'] = (1, 1)
                record.info['XY_STATUS'] = 'violation'
                record.info['XY_REASON'] = 'mendelian_violation'
                record.info['XY_REGION'] = 'X_nonPAR'
                out.write(record)
            old = Path.cwd()
            try:
                os.chdir(directory)
                evaluate(SimpleNamespace(input=str(source), output='out.vcf.gz', tool='bcftools',
                                         sex='male', original=None, par_beds=[], ypar_masked=False))
                with pysam.VariantFile('out.vcf.gz') as vf:
                    record = next(vf)
                    self.assertEqual(record.info['MC_STATUS'], 'violation')
                    self.assertEqual(record.samples['child']['GT'], (1, 1))
                    self.assertEqual(record.info['XY_REASON'], 'mendelian_violation')
                metrics = json.loads(Path('metrics.json').read_text())
                self.assertEqual(metrics['evaluation_method'], 'forked_native_annotations')
                self.assertEqual(metrics['strata']['reason:mendelian_violation']['violation'], 1)
            finally:
                os.chdir(old)


if __name__ == '__main__':
    unittest.main()
