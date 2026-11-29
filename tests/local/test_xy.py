"""Tests for sex chromosome inheritance, BED boundaries, and output contracts."""

import json
import os
import subprocess
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from xy_inheritance import XYRegions, xy_status
from trio_utils import evaluate
import pysam

GIAB = Path(os.environ.get('GIAB_XY_DIR', str(ROOT / 'tests/data/giab_xy')))


class XYTests(unittest.TestCase):
    def setUp(self) -> None:
        scratch = ROOT / '.local/validation/unit'
        scratch.mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=scratch)
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)
        self.files = []
        for chrom in ('X', 'Y'):
            for region, interval in [('PAR', (10, 100)), ('nonPAR', (100, 1000))]:
                path = self.directory / f'chr{chrom}_{region}.bed'
                path.write_text(f'chr{chrom}\t{interval[0]}\t{interval[1]}\n')
                self.files.append(str(path))
        self.regions = XYRegions(self.files)

    def status(
        self, chrom: str, gts: list[tuple], sex: str = 'male', start: int = 200, stop: int = 201
    ) -> tuple:
        return xy_status(
            SimpleNamespace(contig=chrom, start=start, stop=stop, ref='A', alts=('C',)),
            gts,
            sex,
            self.regions,
        )

    def test_male_X(self) -> None:
        self.assertEqual(self.status('X', [(0, 1), (None,), (1,)])[0], 'consistent')
        self.assertEqual(self.status('chrX', [(0, 0), (1,), (1,)])[0], 'violation')

    def test_male_Y(self) -> None:
        self.assertEqual(self.status('Y', [(None,), (1,), (1,)])[0], 'consistent')
        self.assertEqual(self.status('Y', [(1, 1), (0,), (1,)])[0], 'violation')

    def test_female_X(self) -> None:
        self.assertEqual(self.status('X', [(0, 1), (1,), (0, 1)], 'female')[0], 'consistent')
        self.assertEqual(self.status('X', [(1, 1), (1,), (0, 1)], 'female')[0], 'violation')

    def test_PAR(self) -> None:
        rec = SimpleNamespace(contig='X', start=20, stop=21, ref='A', alts=('C',))
        gts = [(0, 1), (0, 1), (1, 1)]
        self.assertEqual(xy_status(rec, gts, 'male', self.regions)[1], 'par_requires_ypar_masked')
        self.assertEqual(xy_status(rec, gts, 'male', self.regions, True)[0], 'consistent')
        rec.contig = 'Y'
        self.assertEqual(xy_status(rec, gts, 'male', self.regions, True)[1], 'y_par_excluded')

    def test_gender_and_female_Y(self) -> None:
        self.assertEqual(self.status('Y', [(None,), (1,), (1,)], 'female')[1], 'female_y_nonpar')
        self.assertEqual(
            self.status('X', [(0, 1), (1,), (1,)], 'unknown')[1], 'unknown_child_sex'
        )

    def test_required_missing(self) -> None:
        self.assertEqual(self.status('X', [(None, 1), (1,), (1,)])[0], 'not_evaluable')
        self.assertEqual(self.status('Y', [(0, 0), (None,), (1,)])[0], 'not_evaluable')

    def test_pseudodiploid(self) -> None:
        self.assertEqual(self.status('Y', [(None,), (1, 1), (1, 1)])[0], 'consistent')
        self.assertEqual(self.status('Y', [(None,), (0, 1), (1, 1)])[1], 'haploid_heterozygous')
        self.assertEqual(self.status('Y', [(None,), (1, None), (1, 1)])[0], 'not_evaluable')

    def test_boundaries(self) -> None:
        gt = [(0, 1), (0, 1), (0, 1)]
        self.assertEqual(self.status('X', gt, start=99, stop=100)[2], 'X_PAR')
        self.assertEqual(self.status('X', gt, start=100, stop=101)[2], 'X_nonPAR')
        self.assertEqual(self.status('X', gt, start=99, stop=101)[1], 'boundary_crossing')
        self.assertEqual(self.status('X', gt, start=1, stop=2)[1], 'unclassified_region')

    def test_insertion_anchor(self) -> None:
        rec = SimpleNamespace(contig='X', start=99, stop=101, ref='AA', alts=('AAAA',))
        self.assertEqual(self.regions.classify(rec), 'X_PAR')

    def test_missing_regions(self) -> None:
        rec = SimpleNamespace(contig='X')
        self.assertEqual(xy_status(rec, [], 'male', XYRegions([]))[1], 'missing_region_resources')
        with self.assertRaises(ValueError):
            XYRegions(self.files[:3])

    def test_invalid_and_overlap(self) -> None:
        path = Path(self.files[0])
        for text in [
            'chrX\t-1\t100\n',
            'chrY\t1\t100\n',
            'chrX\t10\t110\n',
            'chrX\t10\t30\nchrX\t20\t40\n',
        ]:
            path.write_text(text)
            with self.assertRaises(ValueError):
                XYRegions(self.files)
        with self.assertRaises(ValueError):
            XYRegions(self.files + [self.files[0]])

    def test_gap_inside_event_is_not_contained(self) -> None:
        Path(self.files[1]).write_text('chrX\t100\t200\nchrX\t210\t1000\n')
        regions = XYRegions(self.files)
        rec = SimpleNamespace(contig='X', start=190, stop=220, ref='A' * 30, alts=('A',))
        self.assertEqual(regions.classify(rec), 'boundary_crossing')
        rec.start, rec.stop = 200, 210
        self.assertEqual(regions.classify(rec), 'unclassified')

    def test_real_GIAB(self) -> None:
        self.assertTrue(GIAB.is_dir(), f'GIAB fixture directory missing: {GIAB}')
        regions = XYRegions(
            [str(GIAB / f'GRCh38_chr{c}_{r}.bed.gz') for c in ('X', 'Y') for r in ('PAR', 'nonPAR')]
        )
        for start, expected in [
            (10000, 'X_PAR'),
            (50000, 'unclassified'),
            (3000000, 'X_nonPAR'),
            (2781478, 'X_PAR'),
            (2781479, 'X_nonPAR'),
        ]:
            self.assertEqual(
                regions.classify(
                    SimpleNamespace(contig='X', start=start, stop=start + 1, ref='A', alts=('C',))
                ),
                expected,
            )

    def test_summary_omits_nested_provenance(self) -> None:
        metrics = self.directory / 'metrics01'
        metrics.mkdir()
        row = {
            'tool': 'jasmine',
            'consistent': 1,
            'violation': 0,
            'not_evaluable': 0,
            'unsupported': 0,
            'consistency_rate': 1,
            'strata': {},
            'xy_evaluation': {'enabled': True, 'beds': []},
        }
        (metrics / 'metrics.json').write_text(json.dumps(row))
        subprocess.run(
            [sys.executable, str(ROOT / 'bin/summarize.py')], cwd=self.directory, check=True
        )
        text = (self.directory / 'summary.tsv').read_text()
        self.assertNotIn('xy_evaluation', text)
        self.assertNotIn('strata', text)

    def test_empty_vcf_with_regions(self) -> None:
        header = pysam.VariantHeader()
        header.contigs.add('chrX', length=2000)
        header.formats.add('GT', 1, 'String', 'Genotype')
        for role in ('mother', 'father', 'child'):
            header.add_sample(role)
        source = self.directory / 'empty.vcf'
        with pysam.VariantFile(source, 'w', header=header):
            pass
        old = Path.cwd()
        try:
            os.chdir(self.directory)
            evaluate(
                SimpleNamespace(
                    input=str(source),
                    output='empty.vcf.gz',
                    tool='jasmine',
                    sex='male',
                    original=None,
                    par_beds=self.files,
                )
            )
            metrics = json.loads(Path('metrics.json').read_text())
            self.assertEqual(metrics['total'], 0)
            self.assertIsNone(metrics['consistency_rate'])
            self.assertTrue(Path('empty.vcf.gz.tbi').exists())
        finally:
            os.chdir(old)

    def test_vcf_contract(self) -> None:
        header = pysam.VariantHeader()
        header.contigs.add('chrY', length=2000)
        header.formats.add('GT', 1, 'String', 'Genotype')
        header.info.add('SUPP_VEC', 1, 'String', 'Support')
        for role in ('mother', 'father', 'child'):
            header.add_sample(role)
        source = self.directory / 'input.vcf'
        with pysam.VariantFile(source, 'w', header=header) as out:
            rec = out.new_record(contig='chrY', start=200, alleles=('A', 'AT'))
            rec.info['SUPP_VEC'] = '011'
            for role, gt in zip(header.samples, [(0, 0), (1, 1), (1, 1)]):
                rec.samples[role]['GT'] = gt
            out.write(rec)
        old = Path.cwd()
        try:
            os.chdir(self.directory)
            evaluate(
                SimpleNamespace(
                    input=str(source),
                    output='output.vcf.gz',
                    tool='jasmine',
                    sex='male',
                    original=None,
                    par_beds=self.files,
                )
            )
            with pysam.VariantFile('output.vcf.gz') as vf:
                rec = next(vf)
                self.assertEqual(rec.samples['mother']['GT'], (None, None))
                self.assertEqual(rec.samples['father']['GT'], (1, 1))
                self.assertEqual(rec.info['MC_STATUS'], 'consistent')
            metrics = json.loads(Path('metrics.json').read_text())
            self.assertEqual(metrics['consistency_rate'], 1)
            self.assertEqual(len(metrics['xy_evaluation']['beds']), 4)
            self.assertTrue(Path('output.vcf.gz.tbi').exists())
        finally:
            os.chdir(old)


if __name__ == '__main__':
    unittest.main()
