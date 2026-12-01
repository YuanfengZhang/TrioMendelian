#!/usr/bin/env python3
"""Stream sorted C index records to/from project LZ4 Parquet, preserving empty labels."""

import sys
from pathlib import Path
import pyarrow as pa
import pyarrow.csv as csv
import pyarrow.parquet as pq

SCHEMA = pa.schema(
    [
        ('id', pa.int32()),
        ('label', pa.string()),
        ('chrom', pa.string()),
        ('lo', pa.int64()),
        ('hi', pa.int64()),
    ]
)


def pack(path: Path) -> None:
    src = sys.stdin.buffer
    labels: list[str] = []
    line = src.readline()
    while line.startswith(b'L\t'):
        labels.append(line[2:].rstrip(b'\n').decode())
        line = src.readline()
    if not labels or len(set(labels)) != len(labels):
        raise ValueError('Invalid index labels')
    with pq.ParquetWriter(path, SCHEMA, compression='lz4') as writer:
        writer.write_table(
            pa.Table.from_arrays(
                [
                    pa.array(range(len(labels)), pa.int32()),
                    pa.array(labels),
                    *[
                        pa.nulls(len(labels), SCHEMA.field(n).type)
                        for n in ('chrom', 'lo', 'hi')
                    ],
                ],
                schema=SCHEMA,
            )
        )
        while line:
            block = line + src.read(4 << 20)
            if not block.endswith(b'\n'):
                block += src.readline()
            names = ['kind', 'chrom', 'lo', 'hi', 'id']
            tab = csv.read_csv(
                pa.BufferReader(block),
                read_options=csv.ReadOptions(column_names=names, use_threads=False),
                parse_options=csv.ParseOptions(delimiter='\t', quote_char=False),
                convert_options=csv.ConvertOptions(
                    column_types={n: SCHEMA.field(n).type for n in names[1:]}
                ),
            )
            writer.write_table(
                pa.Table.from_arrays(
                    [
                        tab['id'],
                        pa.nulls(len(tab), pa.string()),
                        tab['chrom'],
                        tab['lo'],
                        tab['hi'],
                    ],
                    schema=SCHEMA,
                )
            )
            line = src.readline()


def unpack(path: Path) -> None:
    pf = pq.ParquetFile(path)
    if not pf.schema_arrow.equals(SCHEMA):
        raise ValueError('Not a project BED Parquet index')
    opts = csv.WriteOptions(include_header=False, delimiter='\t', quoting_style='none')
    out = sys.stdout.buffer
    for batch in pf.iter_batches(batch_size=65536, use_threads=False):
        tab = pa.Table.from_batches([batch])
        label_mask = tab['label'].is_valid()
        labels = tab.filter(label_mask)
        intervals = tab.filter(tab['label'].is_null())
        if len(labels):
            for label in labels['label'].to_pylist():
                out.write(b'L\t' + label.encode() + b'\n')
        if len(intervals):
            cols = intervals.select(['chrom', 'lo', 'hi', 'id']).add_column(
                0, 'kind', pa.repeat(pa.scalar('I'), len(intervals))
            )
            buf = pa.BufferOutputStream()
            csv.write_csv(cols, buf, write_options=opts)
            out.write(buf.getvalue())


if __name__ == '__main__':
    {'pack': pack, 'unpack': unpack}[sys.argv[1]](Path(sys.argv[2]))
