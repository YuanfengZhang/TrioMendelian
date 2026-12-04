#!/usr/bin/env python3
"""Stream sorted C index records to project LZ4 Parquet, preserving empty labels."""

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


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] != 'pack':
        sys.exit('Usage: stratify_arrow.py pack FILE.parquet')
    pack(Path(sys.argv[2]))
