"""Exercise parity failures without using either production annotation kernel."""
from pathlib import Path
import sys
import tempfile
import unittest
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
