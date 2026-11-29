"""Generate event and CLI-invalid fixtures without executing native tools."""
import argparse
from pathlib import Path
import subprocess

from event_cases import EVENT_CASES
from oracle_cases import CASES
from run_native import ROOT, fixture


def generate(root: Path) -> None:
    root = root.resolve()
    root.relative_to(ROOT / '.local' / 'validation')
    if subprocess.run(['git', 'check-ignore', '-q', str(root)], cwd=ROOT).returncode:
        raise ValueError('Fixture output must be ignored')
    if subprocess.check_output(['git', 'ls-files', '.local'], cwd=ROOT, text=True).strip():
        raise ValueError('.local has tracked files')
    root.mkdir(parents=True, exist_ok=False)
    for case in EVENT_CASES:
        directory = root / case.name
        fixture(directory, CASES[0])
        for member in ('mother', 'father', 'child'):
            records = getattr(case, member)
            header = ('##fileformat=VCFv4.2\n'
                      f'##contig=<ID={case.chrom},length=1100>\n'
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{member}\n')
            lines = [f'{case.chrom}\t{pos}\t{member}_{index}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n'
                     for index, (pos, ref, alt, gt) in enumerate(records)]
            (directory / f'{member}.vcf').write_text(header + ''.join(lines))
        sex = '2' if case.sex == 'female' else '1'
        (directory / 'trio.ped').write_text(f'F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother {sex} 0\n')
    invalid = root / 'cli'
    context = fixture(invalid, CASES[0])
    for name in ('incomplete_bed', 'duplicate_bed', 'overlap_bed', 'invalid_bed'):
        target = invalid / name
        target.mkdir()
        for source in Path(context['par_dir']).iterdir():
            (target / source.name).write_bytes(source.read_bytes())
    (invalid / 'incomplete_bed' / 'chrY_nonPAR.bed').unlink()
    (invalid / 'duplicate_bed' / 'extra_chrX_PAR.bed').write_text('X\t10\t100\n')
    (invalid / 'overlap_bed' / 'chrX_nonPAR.bed').write_text('X\t50\t800\n')
    (invalid / 'invalid_bed' / 'chrX_PAR.bed').write_text('X\t100\t10\n')
    (invalid / 'male_child.ped').write_text('F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother 1 0\n')
    (invalid / 'mixed_sex.ped').write_text('F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother 1 0\nF sister father mother 2 0\n')
    trio = (invalid / 'trio.vcf').read_text()
    # Include the second child in VCF so ambiguity cannot be mistaken for a missing sample.
    lines: list[str] = []
    for line in trio.splitlines():
        lines.append(line + ('\tsister' if line.startswith('#CHROM') else '\t0/1' if not line.startswith('#') else ''))
    (invalid / 'mixed_sex.vcf').write_text('\n'.join(lines) + '\n')
    (invalid / 'old_xy_header.vcf').write_text(trio.replace('##fileformat=VCFv4.2\n', '##fileformat=VCFv4.2\n##INFO=<ID=XY_STATUS,Number=0,Type=Flag,Description="Incompatible legacy definition">\n'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    generate(parser.parse_args().output)
