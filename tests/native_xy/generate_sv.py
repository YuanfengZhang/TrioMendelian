"""Generate sequence-resolved X SV E2E inputs from portable chr1 fixtures."""
import argparse
import csv
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    output = args.output.resolve()
    output.relative_to(root / '.local/validation')
    output.mkdir(parents=True, exist_ok=False)
    sequence = (root / 'tests/data/reference.fa').read_text().split('>')[1].splitlines()
    bases = ''.join(sequence[1:])
    assert len(bases) == 12000
    (output / 'reference.fa').write_text('>chrX\n' + bases + '\n>chrY\n' + bases + '\n')
    for role in ['mother', 'father', 'child']:
        text = (root / f'tests/data/{role}.sv.vcf').read_text()
        (output / f'{role}.vcf').write_text(text.replace('chr1', 'chrX'))
    par = output / 'par'
    par.mkdir()
    for chrom in ['X', 'Y']:
        (par / f'chr{chrom}_PAR.bed').write_text(f'chr{chrom}\t0\t6000\n')
        (par / f'chr{chrom}_nonPAR.bed').write_text(f'chr{chrom}\t6000\t12000\n')
    for mask in ['false', 'true']:
        with (output / f'batch-{mask}.csv').open('w') as handle:
            writer = csv.writer(handle)
            writer.writerow(['child', 'mother', 'father', 'child_gender', 'type', 'outdir'])
            for sex in ['male', 'female']:
                writer.writerow([str(output / f'{role}.vcf') for role in ['child', 'mother', 'father']] +
                                [sex, 'sv', str(output / f'results-{mask}' / sex)])


if __name__ == '__main__':
    main()
