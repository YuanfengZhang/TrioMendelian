#!/usr/bin/env python3
"""Build deterministic synthetic edge inputs without real sequencing data."""
from pathlib import Path


def main() -> None:
    root: Path = Path(__file__).resolve().parents[1]
    folder: Path = root / 'tests/data/edges'
    folder.mkdir(parents=True, exist_ok=True)
    for chrom in ('X', 'Y'):
        for region, interval in [('PAR', (10, 100)), ('nonPAR', (100, 1000))]:
            (folder / f'chr{chrom}_{region}.bed').write_text(
                f'chr{chrom}\t{interval[0]}\t{interval[1]}\n'
            )
    records: list[tuple[str, int, str, str, str, str, str]] = [
        ('chrX', 1, 'A', 'C', '0/1', '0/1', '0/1'),
        ('chrX', 40, 'A', 'C', '0/1', '0/1', '0/1'),
        ('chrX', 100, 'AA', 'A', '0/1', '0/1', '0/1'),
        ('chrX', 201, 'A', 'C', '0/1', '.', '1'),
        ('chrX', 250, 'A', 'C', '0/0', '0', '1'),
        ('chrX', 301, 'A', 'C', './.', '0', '1'),
        ('chrX', 501, 'A', 'C', '0/1', '1', '0/1'),
        ('chrY', 201, 'A', 'C', '.', '1', '1'),
        ('chrY', 401, 'A', 'C', '.', '0', '1'),
    ]
    header: str = (
        '##fileformat=VCFv4.2\n##contig=<ID=chrX,length=1200>\n##contig=<ID=chrY,length=1200>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
    )
    body: str = ''.join(
        f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t60\tPASS\t.\tGT\t{mother}\t{father}\t{child}\n'
        for chrom, pos, ref, alt, mother, father, child in records
    )
    (folder / 'xy.vcf').write_text(header + body)
    (folder / 'xy.original.vcf').write_text(header + body)
    empty: str = (root / 'tests/data/modules/sv/jasmine.empty.vcf').read_text()
    for role in ('mother', 'father', 'child'):
        (folder / f'{role}.empty.vcf').write_text(empty)
    regions: list[str] = (root / 'tests/data/modules/sv/phab.bed').read_text().splitlines()
    bed: str = '\n'.join([regions[0]] * 100 + regions[1:]) + '\n'
    (folder / 'phab.chunks.bed').write_text(bed)
    reference: str = (root / 'tests/data/reference.fa').read_text()
    lines: list[str] = reference.splitlines()
    sequence: str = ''.join(lines[1:])
    sequence = sequence[:499] + ('C' if sequence[499] != 'C' else 'A') + sequence[500:]
    (folder / 'mismatch.fa').write_text(
        lines[0]
        + '\n'
        + '\n'.join(sequence[i : i + 60] for i in range(0, len(sequence), 60))
        + '\n'
    )


if __name__ == '__main__':
    main()
