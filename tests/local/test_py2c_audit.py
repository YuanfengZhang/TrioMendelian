"""Exercise parity failures without using either production annotation kernel."""
from pathlib import Path
import sys
import tempfile
import unittest
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts'))
from audit_py2c import vcfs

HEADER='''##fileformat=VCFv4.2
##fileDate=20260101
##contig=<ID=chr1,length=100>
##INFO=<ID=N,Number=1,Type=Integer,Description="Test">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild
'''
ROW='chr1\t12\t.\tA\tG,T\t.\tPASS\tN=1\tGT\t0|1\n'


class Parity(unittest.TestCase):
    def test_literal_explicit_end(self) -> None:
        # pysam hides END in rec.info even though the literal INFO token survives.
        header = HEADER.replace('#CHROM', '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n#CHROM')
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp)/name for name in ('explicit.vcf', 'absent.vcf')]
            for path, body in zip(paths, (ROW.replace('N=1', 'N=1;END=12'), ROW)):
                path.write_text(header + body)
            for pair in (paths, [Path(pysam.tabix_index(str(p), preset='vcf', keep_original=True)) for p in paths]):
                for path in pair:
                    with pysam.VariantFile(path) as reader:
                        rec = next(reader)
                        self.assertEqual(rec.stop, 12)
                        self.assertEqual(dict(rec.info), {'N': 1})
                for left, right in (pair, pair[::-1]):
                    with self.assertRaisesRegex(ValueError, 'VCF record 1'):
                        vcfs(left, right, False)

    def test_command_provenance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            a,b=Path(tmp)/'a.vcf',Path(tmp)/'b.vcf'
            left='##bcftools_viewCommand=view -f PASS /work/aa/123/input.vcf; Date=Mon Nov 30 12:00:00 2026'
            right=left.replace('/aa/123','/bb/456').replace('12:00:00','13:45:01')
            pairs=[['/work/aa/123','/work/bb/456']]
            def write(p: Path, cmd: str) -> None:
                p.write_text(HEADER.replace('#CHROM',cmd+'\n#CHROM')+ROW)
            write(a,left); write(b,right)
            self.assertEqual(vcfs(a,b,False,workdir_pairs=pairs)['header_waivers'],
                             [dict(field='bcftools_command_provenance',left=left,right=right)])
            with self.assertRaises(ValueError): vcfs(a,b,False)
            for changed in (right.replace('PASS','FAIL'),right.replace('input.vcf','other.vcf'),
                            right.replace('/456/','/4567/'),right.replace('13:45:01','bad'),
                            right.replace('viewCommand','sortCommand'),right+' -O b'):
                write(b,changed)
                with self.assertRaises(ValueError): vcfs(a,b,False,workdir_pairs=pairs)

    def test_mutations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            a,b=Path(tmp)/'a.vcf',Path(tmp)/'b.vcf'; first=ROW; second=ROW.replace('0|1','1|2'); a.write_text(HEADER+first+second)
            b.write_text(HEADER.replace('20260101','20261130')+first+second)
            out=vcfs(a,b,False,True); self.assertEqual((out['duplicate_exact_keys'],out['conflicting_gt_repetitions']),(1,1))
            for label,body in {'lost_duplicate':first,'order':second+first,'phase':first+second.replace('1|2','1/2'),
                               'allele_order':first+second.replace('G,T','T,G'),'INFO':first+second.replace('N=1','N=2')}.items():
                with self.subTest(label=label):
                    b.write_text(HEADER+body)
                    with self.assertRaises(ValueError): vcfs(a,b,False)


if __name__=='__main__': unittest.main()
