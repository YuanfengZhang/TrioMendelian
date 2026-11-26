"""Generate deterministic SVs covering GIAB PAR, nonPAR, gaps, and boundary crossings."""

from pathlib import Path
import random
import sys


def main() -> None:
    root = Path(sys.argv[1])
    root.mkdir(parents=True, exist_ok=True)
    rng = random.Random(2301)
    sequences = {chrom: ''.join(rng.choices('ACGT', k=3100000)) for chrom in ('chrX', 'chrY')}
    with (root / 'reference.fa').open('w') as out:
        for chrom, sequence in sequences.items():
            out.write(f'>{chrom}\n')
            out.write('\n'.join(sequence[i : i + 60] for i in range(0, len(sequence), 60)) + '\n')
    # Use homozygous pseudo-diploid calls to test haploid compatibility; GT=0/0 records are dropped during splitting.
    events = [
        ('chrX', 1000000, 'par_good', ['0/1', '0/1', '1/1'], 0),
        ('chrX', 1100000, 'par_bad', ['1/1', '1/1', '0/1'], 0),
        ('chrX', 3000000, 'x_nonpar', ['0/1', '0/0', '1/1'], 0),
        ('chrX', 3020000, 'female_x_good', ['0/1', '1/1', '0/1'], 0),
        ('chrX', 3040000, 'female_x_bad', ['1/1', '1/1', '0/1'], 0),
        ('chrY', 3000000, 'y_nonpar', ['0/0', '1/1', '1/1'], 0),
        ('chrX', 50000, 'gap', ['0/1', '0/1', '0/1'], 0),
        ('chrX', 2781300, 'boundary', ['0/1', '0/1', '0/1'], 400),
    ]
    header = '##fileformat=VCFv4.2\n' + ''.join(
        f'##contig=<ID={c},length={len(s)}>\n' for c, s in sequences.items()
    )
    header += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    for index, role in enumerate(('mother', 'father', 'child')):
        rows = []
        for chrom, pos, name, gts, deletion in sorted(events, key=lambda e: (e[0], e[1])):
            seq = sequences[chrom]
            ref = seq[pos - 1 : pos + deletion]
            alt = ref[0] if deletion else ref + ''.join(random.Random(pos).choices('ACGT', k=80))
            rows.append(f'{chrom}\t{pos}\t{name}\t{ref}\t{alt}\t60\tPASS\t.\tGT\t{gts[index]}\n')
        (root / f'{role}.vcf').write_text(
            header
            + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
            + role
            + '\n'
            + ''.join(rows)
        )
    direct_header = header + '##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description="Support">\n'
    direct_header += (
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
    )
    direct = [
        ('chrX', 3000000, '101', '0/1\t0/0\t1/1'),
        ('chrY', 3000000, '011', '0/0\t1/1\t1/1'),
        ('chrX', 1000000, '111', '1/1\t1/1\t0/1'),
    ]
    (root / 'direct.vcf').write_text(
        direct_header
        + ''.join(
            f'{c}\t{p}\t.\tA\tAT\t60\tPASS\tSUPP_VEC={v}\tGT\t{g}\n'
            for c, p, v, g in sorted(direct)
        )
    )


if __name__ == '__main__':
    main()
