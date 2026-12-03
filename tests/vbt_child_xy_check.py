"""Check a real two-stream VBT run: native child VCF, off/on assessment dirs."""
import json
import sys
from pathlib import Path

import pysam


def check(native_path: str, off: Path, on: Path) -> None:
    with pysam.VariantFile(native_path) as raw, pysam.VariantFile(on / 'child.xy.scored.vcf') as scored:
        rows = list(zip(raw, scored, strict=True))
        assert len(rows) == 5
        for a, b in rows:
            assert (a.contig, a.pos, a.alleles) == (b.contig, b.pos, b.alleles)
            assert dict(a.samples['child']) == dict(b.samples['child'])
            assert all(b.info[k] == v for k, v in a.info.items())
            if a.pos == 20:
                assert (b.info['MC_STATUS'], b.info['MC_ASSUMED_PARENT'], b.info['MC_ASSUMED_SOURCE']) == ('consistent_assumed_ref', 'father', 'no_record')
            else:
                assert b.info['MC_STATUS'] == a.info['XY_STATUS']
                assert 'MC_ASSUMED_SOURCE' not in b.info
    assert not (off / 'child.xy.scored.vcf').exists()
    m, n = (json.loads((p / 'metrics.json').read_text()) for p in (off, on))
    assert m['total'] == n['total'] == 18
    assert m['native_source_counts'] == n['native_source_counts']
    assert n['strata']['chrX'] == {'consistent': 4, 'consistent_assumed_ref': 1}
    assert m['strata']['chrX'] == {'consistent': 5}


if __name__ == '__main__':
    check(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))

# Independently vary proof, source genotype, and native event multiplicity.
def negative_controls(run: Path, directory: Path) -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
    from vbt_child_xy import par_decisions
    from xy_inheritance import XYRegions
    regions = XYRegions([str(p) for p in (run / 'xy_resources').glob('*')])
    native = next((run / 'native').glob('*_child_xy.vcf'))
    with pysam.VariantFile(run / 'merged.proven.vcf.gz') as merged:
        header = str(merged.header)
        row = next(str(r) for r in merged if r.contig == 'chrX' and r.pos == 20)
    original = directory / 'control-source.vcf'
    def decide(child: Path = native, masked: bool = True, sex: str = 'female') -> dict:
        return par_decisions(child, str(original), regions, sex, masked)
    for s in ('', row + row, row.replace('father:no_record', 'mother:no_record'), row.replace('./.:', '0/.:')):
        original.write_text(header + s)
        assert not decide()
    original.write_text(header + row)
    assert not decide(masked=False) and not decide(sex='unknown')
    text = native.read_text()
    line = next(s for s in text.splitlines(True) if s.startswith('chrX\t20\t'))
    test_child = directory / 'control-child.vcf'
    for altered in (text.replace(line, ''), text + line, text.replace(line, line.replace('0/1:', '1/1:'))):
        test_child.write_text(altered)
        assert not decide(test_child)
    fields = row.rstrip().split('\t')
    fields[9] = fields[9].replace('0/1:', '0/0:')
    fields[11] = fields[11].replace('0/1:', '1/1:')
    original.write_text(header + '\t'.join(fields) + '\n')
    assert next(iter(decide(test_child).values())) == ('violation_assumed_ref', 'father', 'no_record')


if __name__ == '__main__' and len(sys.argv) == 5:
    negative_controls(Path(sys.argv[4]), Path(sys.argv[3]))
