#!/usr/bin/env python3
"""Generate deterministic, sequence-resolved test variants with known inheritance."""
from pathlib import Path
import random


def main() -> None:
    root = Path(__file__).resolve().parents[1] / 'tests/data'
    random.seed(17)
    ref = ''.join(random.choice('ACGT') for _ in range(12000))
    (root / 'reference.fa').write_text(
        '>chr1\n' + '\n'.join(ref[i : i + 60] for i in range(0, len(ref), 60)) + '\n'
    )
    gts = [
        ('0/1', '0/0', '0/1'),
        ('0/0', '0/0', '0/1'),
        ('1/1', '0/1', '0/1'),
        ('0/1', '0/1', './.'),
        ('1/1', '1/1', '0/1'),
    ]
    for j, role in enumerate(('mother', 'father', 'child')):
        header = '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=12000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        header += '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + role + '\n'
        sm, sv = [], []
        for i, trio in enumerate(gts):
            pos = 500 + i * 500
            alt = next(c for c in 'ACGT' if c != ref[pos - 1])
            sm.append(f'chr1\t{pos}\t.\t{ref[pos-1]}\t{alt}\t60\tPASS\t.\tGT\t{trio[j]}\n')
            pos = 4000 + i * 1500
            # Distinct inserted sequences avoid accidental repeat ambiguity.
            ins = ''.join(random.Random(i + 100).choices('ACGT', k=80))
            sv.append(
                f'chr1\t{pos}\t.\t{ref[pos-1]}\t{ref[pos-1]+ins}\t60\tPASS\t.\tGT\t{trio[j]}\n'
            )
        (root / f'{role}.vcf').write_text(header + ''.join(sm))
        (root / f'{role}.sv.vcf').write_text(header + ''.join(sv))
        unsupported_header = header.replace(
            '##FORMAT=',
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n##FORMAT=',
        )
        unsupported_record = (
            f'chr1\t2500\tunsupported\t{ref[2499]}\t<DEL>\t60\tPASS\t'
            'SVTYPE=DEL;END=2600\tGT\t0/1\n'
        )
        (root / f'{role}.unsupported.vcf').write_text(unsupported_header + unsupported_record)


if __name__ == '__main__':
    main()
