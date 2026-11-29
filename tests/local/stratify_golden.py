"""Independent oracle. Usage: python stratify_golden.py EXECUTABLE WORK_DIR."""
from pathlib import Path
import subprocess
import sys
import pysam

STATES = ('consistent', 'violation', 'not_evaluable', 'unsupported')
HEADER = ('##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c},length=100>\n' for c in ('1', '2', 'X'))
          + ''.join(f'##INFO=<ID={k},Number=1,Type=String,Description="State">\n'
                    for k in ('MC_STATUS', 'XY_STATUS', 'XY_REASON', 'XY_REGION'))
          + '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
          + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
# Explicit expected affected zero-based bases; no backend normalization or query code.
CASES = [('1', 1, 'A', 'TA', '', 0, {-1, 0}), ('1', 1, 'A', 'AT', '', 0, {0, 1}), ('1', 10, 'A', 'AT', '', 1, {9, 10}),
         ('1', 20, 'ATCG', 'AG', '', 2, {20, 21}), ('1', 30, 'AAC', 'AC,AGC', '', 3, {29, 30}),
         ('1', 40, 'A', '<DEL>', ';END=44', 0, set(range(39, 44))),
         ('1', 50, 'AC', 'A]2:70]', '', 1, {49, 50}), ('1', 100, 'A', 'AT', '', 0, {99, 100}),
         ('2', 10, 'A', 'G', '', 3, {9})]


def run(exe: str, work: Path) -> None:
    work.mkdir(exist_ok=True, parents=True)
    records = [(c, pts, state) for c, _, _, _, _, state, pts in CASES]
    vcf = work / 'anno.vcf'
    vcf.write_text(HEADER + ''.join(f'{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\tMC_STATUS={STATES[s]}{extra}\n'
                                   for c, p, r, a, extra, s, _ in CASES))
    zipped = pysam.tabix_index(str(vcf), preset='vcf', force=True)
    xy = work / 'trio_child_xy.vcf'
    xy.write_text(HEADER + 'X\t5\t.\tA\tT\t.\tPASS\tXY_REGION=X_nonPAR;XY_STATUS=consistent;XY_REASON=pass\n'
                  + 'X\t6\t.\tA\tC\t.\tPASS\t.\n')
    (work / 'trio_father_xy.vcf').write_text(xy.read_text())
    records.extend([('X', {4}, 0), ('X', {5}, 2)])
    beds = {'all': [(c, 0, 100) for c in ('1', '2', 'X')], 'none': [],
            'dedup': [('1', 8, 10), ('1', 8, 10), ('1', 9, 11), ('1', 11, 12)],
            'wrong_contig': [('chr1', 0, 100)]}
    beds.update({f'{c}_{i}': [(c, i, i + 1)] for c in ('1', '2', 'X') for i in range(100)})
    intervals = sorted((c, start, end, j) for j, bed in enumerate(beds.values()) for c, start, end in bed)
    index = work / 'prepared.tsv'
    index.write_text(''.join(f'L\t{name}\n' for name in beds)
                     + ''.join(f'I\t{c}\t{a}\t{b}\t{j}\n' for c, a, b, j in intervals))
    for use_child in (False, True):
        rows = ['stratum\ttotal\t' + '\t'.join(STATES) + '\tevaluable\tevaluable_fraction\tconsistency_rate']
        for label, bed in beds.items():
            counts = [0] * 4
            for c, pts, state in (records if use_child else records[:-2]):
                covered = {p for p in pts if any(c == chrom and a <= p < b for chrom, a, b in bed)}
                if (covered == pts if c == '1' and pts in ({-1, 0}, {0, 1}, {9, 10}, {99, 100}) else bool(covered)):
                    counts[state] += 1
            n, ev = sum(counts), sum(counts[:2])
            rows.append('\t'.join(map(str, (label, n, *counts, ev, f'{ev/n:.8f}' if n else 'NA',
                                            f'{counts[0]/ev:.8f}' if ev else 'NA'))))
        expected = ('\n'.join(rows) + '\n').encode()
        for workers in (1, 2, 4, 8):
            output = work / f'{use_child}-{workers}.tsv'
            subprocess.run([exe, '--index', index, '--vcf', zipped, '--workers', str(workers), '--output', output,
                            *(['--child-xy', xy] if use_child else [])], check=True)
            if output.read_bytes() != expected:
                (work / 'expected.tsv').write_bytes(expected)
                raise AssertionError(f'{output} differs from expected.tsv')


if __name__ == '__main__':
    run(sys.argv[1], Path(sys.argv[2]))
