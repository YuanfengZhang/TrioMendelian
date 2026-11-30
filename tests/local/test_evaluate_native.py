"""Native adapter tests. Set TRIO_EVALUATE_ORACLE to the pre-port trio_utils.py for a full differential."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[2]
HEADER = '''##fileformat=VCFv4.2
##contig=<ID=1>
##contig=<ID=2>
##contig=<ID=MT>
##contig=<ID=X>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=MCP,Number=.,Type=String,Description="Ploidy mismatch">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##INFO=<ID=MERR,Number=1,Type=Integer,Description="Errors">
##INFO=<ID=MCU,Number=0,Type=Flag,Description="Unknown">
##INFO=<ID=MCV,Number=0,Type=Flag,Description="Violation">
##INFO=<ID=MD,Number=1,Type=Integer,Description="Decision">
##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description="Support">
##INFO=<ID=XY_STATUS,Number=1,Type=String,Description="State">
##INFO=<ID=XY_REGION,Number=1,Type=String,Description="Region">
##INFO=<ID=XY_REASON,Number=1,Type=String,Description="Reason">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather
'''


def row(pos: int, annotation: str = '.', gt: str = '1|0 0/1 0/0', alt: str = 'T',
        chrom: str = '1', fmt: str = 'GT') -> str:
    return '\t'.join([chrom, str(pos), '.', 'A', alt, '.', 'PASS', annotation, fmt, *gt.split()]) + '\n'


class EvaluateTests(unittest.TestCase):
    def setUp(self) -> None:
        scratch = ROOT / '.local/validation/unit'
        scratch.mkdir(parents=True, exist_ok=True)
        temp = tempfile.TemporaryDirectory(dir=scratch)
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)

    def invoke(self, tool: str, rows: list[str], original: list[str] | None = None,
               valid: bool = True) -> list[str]:
        source = self.work / 'in.vcf'
        source.write_text(HEADER + ''.join(rows))
        args = ['evaluate', '--tool', tool, '--input', str(source)]
        if original is not None:
            origin = self.work / 'original.vcf'
            origin.write_text(HEADER + ''.join(original))
            args += ['--original', str(origin)]
        scripts = [ROOT / 'bin/trio_utils.py']
        if os.environ.get('TRIO_EVALUATE_ORACLE'):
            scripts.append(Path(os.environ['TRIO_EVALUATE_ORACLE']))
        results = []
        states = []
        for i, script in enumerate(scripts):
            directory = self.work / str(i)
            directory.mkdir(exist_ok=True)
            env = dict(os.environ, PYTHONPATH=str(ROOT / 'bin'))
            proc = subprocess.run([sys.executable, str(script), *args], cwd=directory,
                                  capture_output=True, text=True, env=env)
            self.assertEqual(proc.returncode == 0, valid, proc.stderr)
            if not valid:
                continue
            with pysam.VariantFile(directory / 'trio.annotated.vcf.gz') as vf:
                records = list(vf)
                self.assertEqual(list(map(str, records)), list(map(str, vf.fetch())))
                states = [r.info['MC_REASON'] for r in records]
                results.append((str(vf.header), list(map(str, records)),
                                json.loads((directory / 'metrics.json').read_text()),
                                (directory / 'metrics.tsv').read_text()))
        if len(results) == 2:
            self.assertEqual(results[0], results[1])
        return states

    def test_five_tools(self) -> None:
        for tool in ('bcftools', 'rtgtools', 'survivor', 'jasmine', 'vbt'):
            with self.subTest(tool=tool):
                annotations = 'MD=2;MERR=0;MCV;SUPP_VEC=111'
                rows = [row(1, annotations, alt='T,C'), row(2, 'SUPP_VEC=011;MCU'),
                        row(3, annotations, gt='1 1 0'), row(4, annotations, gt='0/. 1 0'),
                        row(5, annotations, chrom='MT'), row(6, annotations, chrom='X')]
                if tool == 'rtgtools':
                    rows.insert(2, row(2, 'MCU', '1/0:. 0/1:haploid 0/0:.', fmt='GT:MCP'))
                expected = {'bcftools': ['native_MERR', 'native_annotation_absent'],
                            'rtgtools': ['native_MCV', 'native_MCU', 'native_ploidy_mismatch'],
                            'survivor': ['transmission', 'missing_GT'], 'jasmine': ['transmission', 'missing_GT'],
                            'vbt': ['native_MD', 'native_MD']}[tool]
                self.assertEqual(self.invoke(tool, rows, rows if tool == 'vbt' else None),
                                 expected + ['non_diploid', 'missing_GT', 'sex_or_noncanonical_contig',
                                             'unknown_child_sex' if tool in ('jasmine', 'survivor') else 'native_annotation_absent'])

    def test_vbt_last_wins_reusable_ordered_key(self) -> None:
        first, last = row(1, alt='C,T'), row(1, gt='2|. 1|0 0/2', alt='C,T')
        other = row(2, alt='G')
        queries = [row(1, 'MD=2', alt='C,T')] * 2 + [row(1, 'MD=2', alt='T,C'), row(2, 'MD=1', alt='G')]
        for original in ([first, last, other], [first, other, last]):
            self.assertEqual(self.invoke('vbt', queries, original),
                             ['missing_GT', 'missing_GT', 'representation_not_exactly_mappable', 'native_MD'])

    def test_vbt_query_contig_order_differs(self) -> None:
        self.assertEqual(self.invoke('vbt', [row(1, 'MD=2', chrom='2'), row(1, 'MD=1')],
                                     [row(1), row(1, chrom='2')]), ['native_MD'] * 2)

    def test_sv_prepare_exclusions_are_counted_at_write(self) -> None:
        ref = self.work / 'ref.fa'
        ref.write_text('>1\n' + 'A' * 500 + '\n')
        pysam.faidx(str(ref))
        inputs = []
        for i, role in enumerate(('mother', 'father', 'child')):
            path = self.work / f'{role}.vcf'
            path.write_text(HEADER + row(1, alt='ATTT') + row(2, alt='<DEL>') * i)
            inputs.append(str(path))
        subprocess.run([sys.executable, str(ROOT / 'bin/trio_utils.py'), 'sv-prepare',
                        '--reference', str(ref), '--min-size', '2', '--inputs', *inputs],
                       cwd=self.work, check=True)
        counts = json.loads((self.work / 'unsupported.metrics.json').read_text())
        self.assertEqual(counts, {'mother': 0, 'father': 1, 'child': 2})
        for role, count in counts.items():
            with pysam.VariantFile(self.work / f'{role}.unsupported.vcf.gz') as vf:
                self.assertEqual([r.info['MC_REASON'] for r in vf.fetch()],
                                 ['symbolic_breakend_or_size'] * count)

    def test_serialized_end_across_gt_rewrites(self) -> None:
        # Only the literal INFO column distinguishes an implicit stop from END=POS.
        for tool in ('jasmine', 'survivor', 'vbt', 'bcftools', 'rtgtools'):
            with self.subTest(tool=tool):
                cases = [('AT', 1, None), ('AT', None, None), ('AT', 10, 10),
                         ('<DEL>', None, 4), ('<DEL>', 5, 5), ('T,<DEL>', 16, 16),
                         ('A]2:20]', 7, None), ('*', 8, None)]
                rows = [row(i, 'SUPP_VEC=' + ('011' if i % 2 else '111') + ';MD=1;MERR=0'
                            + (f';END={end}' if end is not None else ''), alt=alt)
                        for i, (alt, end, _) in enumerate(cases, 1)]
                self.invoke(tool, rows, rows if tool == 'vbt' else None)
                with gzip.open(self.work / '0/trio.annotated.vcf.gz', 'rt') as src:
                    ends = [[v for v in line.split('\t')[7].split(';') if v.startswith('END=')]
                            for line in src if not line.startswith('#')]
                self.assertEqual(ends, [[f'END={expected}'] if expected else []
                                        for _, _, expected in cases])

    def test_invalid_annotations(self) -> None:
        for tool in ('survivor', 'jasmine'):
            self.invoke(tool, [row(1, 'SUPP_VEC=31')], valid=False)
        self.invoke('bcftools', [row(1, 'XY_STATUS=consistent;XY_REGION=X_nonPAR;XY_REASON=mendelian_violation',
                                           chrom='X')], valid=False)
