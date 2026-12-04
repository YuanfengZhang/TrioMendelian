"""Run: python test_parquet_index.py /path/to/stratify-count /path/to/scratch"""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pyarrow as pa
import pyarrow.parquet as pq


def check(binary: Path, work: Path) -> None:
    schema = pa.schema(
        [
            ('id', pa.int32()),
            ('label', pa.string()),
            ('chrom', pa.string()),
            ('lo', pa.int64()),
            ('hi', pa.int64()),
        ]
    )
    labels = [(0, 'Z', None, None, None), (1, 'empty', None, None, None)]
    span = (0, None, '1', 1, 2)
    index = work / 'read only index.parquet'
    text = work / 'index.tsv'
    text.write_text('L\tZ\nL\tempty\nI\t1\t1\t2\t0\n')
    vcf = work / 'sites.vcf'
    vcf.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=1>\n'
        '##INFO=<ID=MC_STATUS,Number=1,Type=String,Description="State">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        + ''.join(
            f'1\t{i}\t.\tA\tC\t.\tPASS\tMC_STATUS=consistent\n' for i in (1, 2, 3)
        )
    )
    out = work / 'counts.tsv'

    def run(*options: object, ok: bool = True) -> bytes:
        out.unlink(missing_ok=True)
        proc = subprocess.run(
            [
                binary,
                *map(str, options),
                '--vcf',
                vcf,
                '--workers',
                '1',
                '--output',
                out,
            ],
            capture_output=True,
        )
        assert (proc.returncode == 0) == ok, (options, proc.stderr)
        assert out.exists() == ok and proc.returncode >= 0
        return out.read_bytes() if ok else b''

    def write(rows: list[tuple], fields: pa.Schema = schema) -> None:
        table = pa.Table.from_pylist(
            [dict(zip(fields.names, row)) for row in rows], schema=fields
        )
        pq.write_table(table, index, compression='lz4', row_group_size=1)

    write([*labels, span])
    index.chmod(0o444)
    before = index.read_bytes()
    result = run('--index', index)
    assert index.read_bytes() == before
    assert result.splitlines()[1:] == [
        b'Z\t1\t1\t0\t0\t0\t1\t1.00000000\t1.00000000\t0\t0\t1\t1.00000000',
        b'empty\t0\t0\t0\t0\t0\t0\tNA\tNA\t0\t0\t0\tNA',
    ]
    run('--index', text, ok=False)
    run('--index-parquet', index, ok=False)
    run('--index', index, '--index', index, ok=False)
    index.chmod(0o644)
    for rows in (
        [],
        [labels[1]],
        [*labels, (2, 'Z', None, None, None)],
        [*labels, (None, None, '1', 1, 2)],
        [*labels, (0, None, '1', None, 2)],
        [(0, 'Z', '1', None, None)],
        [*labels, (2, None, '1', 1, 2)],
        [*labels, (0, None, '1', -1, 2)],
        [*labels, (0, None, '1', 2, 2)],
        [*labels, span, (0, None, '1', 0, 2)],
        [labels[0], span, labels[1]],
    ):
        write(rows)
        run('--index', index, ok=False)
    write(labels, schema.set(0, pa.field('id', pa.int64())))
    run('--index', index, ok=False)
    index.write_bytes(before[:-8])
    run('--index', index, ok=False)


if __name__ == '__main__':
    with TemporaryDirectory(dir=sys.argv[2]) as tmp:
        check(Path(sys.argv[1]).resolve(), Path(tmp))
