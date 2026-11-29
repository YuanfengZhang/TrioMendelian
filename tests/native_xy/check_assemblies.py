"""Real-reference/BED integration checks; no modified user reference or network."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import pysam

from run_native import ROOT


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adapter', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--grch38-reference',type=Path,required=True)
    parser.add_argument('--chm13-reference',type=Path,required=True)
    parser.add_argument('--grch38-bed',type=Path,default=ROOT/'tests/data/giab_xy')
    parser.add_argument('--chm13-bed',type=Path,default=ROOT/'tests/data/chm13_xy')
    args = parser.parse_args()
    root = args.output.resolve()
    root.relative_to(ROOT / '.local/validation')
    if subprocess.run(['git', 'check-ignore', '-q', str(root)], cwd=ROOT).returncode:
        raise ValueError('Output must be ignored')
    if subprocess.check_output(['git', 'ls-files', '.local'], cwd=ROOT, text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True, exist_ok=False)
    adapter = json.loads(args.adapter.read_text())
    binary = adapter['argv'][0]
    env = os.environ | adapter['env'] | {'TMPDIR': str(root)}
    setups = [
        ('GRCh38', args.grch38_reference, args.grch38_bed,
         {'X': [(10000,2781479),(155701382,156030895)], 'Y': [(10000,2781479),(56887902,57217415)]}),
        ('CHM13', args.chm13_reference, args.chm13_bed,
         {'X': [(0,2394410),(153925834,154259566)], 'Y': [(0,2458320),(62122809,62460029)]}),
    ]
    results: list[dict[str, object]] = []
    for assembly, reference, source, spans in setups:
        bed = root / assembly
        bed.mkdir()
        for path in source.glob('*.bed.gz'):
            (bed / path.name).write_bytes(path.read_bytes())
        manifest = 'chrom\tstart\tend\tregion\n'
        for chrom, intervals in spans.items():
            for index, (start, stop) in enumerate(intervals, 1):
                manifest += f'chr{chrom}\t{start}\t{stop}\tPAR{index}\n'
        (bed / 'par_regions.tsv').write_text(manifest)
        # No complement inference: expectation for PAR interiors comes from canonical
        # intervals; eligibility itself is verified against actual official BED.
        with pysam.FastaFile(str(reference)) as fasta:
            for chrom, intervals in spans.items():
                seq = 'chr' + chrom if 'chr' + chrom in fasta.references else chrom
                for index, (start, stop) in enumerate(intervals, 1):
                    for label, position in [('first', start), ('last', stop - 1)]:
                        for alias in (chrom, 'chr' + chrom):
                            name = f'{assembly}_{alias}_PAR{index}_{label}'
                            ref = fasta.fetch(seq, position, position + 1).upper()
                            alt = 'C' if ref != 'C' else 'A'
                            text = ('##fileformat=VCFv4.2\n'
                                    f'##contig=<ID={alias},length={fasta.get_reference_length(seq)}>\n'
                                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
                                    f'{alias}\t{position+1}\t{name}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1\t0/1\t1/1\n')
                            vcf = root / (name + '.vcf')
                            vcf.write_text(text)
                            command = [binary, '+mendelian2', str(vcf), '-p', 'child,father,mother', '--child-sex','male','--par-dir',str(bed),'--ypar-masked','-m','a']
                            p = subprocess.run(command, capture_output=True, text=True, env=env)
                            (root / (name + '.stdout')).write_text(p.stdout)
                            (root / (name + '.stderr')).write_text(p.stderr)
                            coverage: list[str] = []
                            for category in ('PAR', 'nonPAR'):
                                for bed_path in bed.glob(f'*chr{chrom}_{category}.bed.gz'):
                                    with gzip.open(bed_path, 'rt') as handle:
                                        for line in handle:
                                            fields = line.split()
                                            if len(fields) >= 3 and int(fields[1]) <= position < int(fields[2]):
                                                coverage.append(category)
                            if coverage == ['PAR']:
                                status = 'consistent' if chrom == 'X' else 'not_evaluable'
                                region = f'{chrom}_PAR{index}'
                                reason = 'pass' if chrom == 'X' else 'y_par_excluded'
                            elif coverage == ['nonPAR']:
                                status = 'consistent' if chrom == 'X' else 'not_evaluable'
                                region = f'{chrom}_nonPAR'
                                reason = 'pass' if chrom == 'X' else 'haploid_heterozygous'
                            else:
                                status, region, reason = 'not_evaluable', 'unclassified', 'unclassified_region'
                            results.append({'case': name, 'exit': p.returncode, 'bed_coverage': coverage, 'pass': p.returncode == 0 and f'XY_STATUS={status}' in p.stdout and f'XY_REGION={region}' in p.stdout and f'XY_REASON={reason}' in p.stdout})
    identity = {'binary_sha256': hashlib.sha256(Path(binary).read_bytes()).hexdigest(),
                'plugin_sha256': hashlib.sha256((Path(adapter['env']['BCFTOOLS_PLUGINS'])/'mendelian2.so').read_bytes()).hexdigest()}
    (root / 'results.json').write_text(json.dumps({'identity':identity,'checks':results},indent=2)+'\n')
    print(json.dumps([item for item in results if not item['pass']], indent=2))
    return int(any(not item['pass'] for item in results))


if __name__ == '__main__':
    raise SystemExit(main())
