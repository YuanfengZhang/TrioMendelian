"""Prove missing parents without inferring through decomposition or realignment."""
import argparse
import re
from contextlib import ExitStack
from typing import Optional

import pysam
from sv_reference import ROLES
from xy_inheritance import XYRegions

TAG = 'TRIO_MISSING_PROOF'


def genotype(record: pysam.VariantRecord, role: Optional[str] = None) -> tuple:
    sample = record.samples[role] if role else next(iter(record.samples.values()))
    return tuple(sorted(a if a is not None else -1 for a in sample.get('GT') or ()))


def exact(row: pysam.VariantRecord, other: pysam.VariantRecord) -> bool:
    return (row.pos, row.stop, row.alleles) == (other.pos, other.stop, other.alleles)


def proof(row: pysam.VariantRecord, raw: dict, prepared: dict, par: XYRegions) -> Optional[str]:
    chrom = row.contig.removeprefix('chr')
    if not (chrom in {str(i) for i in range(1, 23)} or chrom == 'X' and any(
            a <= row.start and row.stop <= b for a, b in par.intervals.get(('X', 'PAR'), []))):
        return None
    if (len(row.alleles) != 2 or not all(re.fullmatch('[ACGT]+', a) for a in row.alleles)
            or row.stop != row.start + len(row.ref) or set(row.filter) - {'PASS'}):
        return None
    missing = []
    for role in ROLES:
        gt = genotype(row, role)
        if any(row.contig not in source[role].header.contigs for source in (raw, prepared)):
            return None
        before, after = (list(src[role].fetch(row.contig, row.start, row.stop)) for src in (raw, prepared))
        if not before and not after and gt == (-1, -1):
            missing.append((role, 'no_record'))
            continue
        if any(len(hits) != 1 or not exact(row, hits[0]) or genotype(hits[0]) != gt or
               set(hits[0].filter) - {'PASS'} for hits in (before, after)):
            return None
        if gt == (-1, -1):
            missing.append((role, 'no_call'))
        elif gt not in ((0, 0), (0, 1), (1, 1)):
            return None
    return ':'.join(missing[0]) if len(missing) == 1 and missing[0][0] != 'child' else None


def annotate(merged: str, output: str, native: Optional[str], par_beds: list) -> None:
    par = XYRegions(par_beds)
    with ExitStack() as stack:
        def load(path: str) -> pysam.VariantFile:
            return stack.enter_context(pysam.VariantFile(path))
        raw, prepared = ({r: load(f'{r}.{stage}.vcf.gz') for r in ROLES} for stage in ('raw', 'input'))
        original = load(merged)
        records = load(native) if native else original
        if TAG in records.header.info or TAG in original.header.info:
            raise ValueError(f'Reserved input INFO/{TAG}')
        records.header.info.add(TAG, 1, 'String', 'Verified original missing parent and source')
        out = stack.enter_context(pysam.VariantFile(output, 'wz', header=records.header))
        for row in records:
            source = row
            if native:
                hits = list(original.fetch(row.contig, row.start, row.stop)) if row.contig in original.header.contigs else []
                source = hits[0] if len(hits) == 1 and exact(row, hits[0]) and all(
                    genotype(row, r) == genotype(hits[0], r) for r in ROLES) else None
            if source is not None and not (set(row.filter) - {'PASS'}):
                value = proof(source, raw, prepared, par)
                if value:
                    row.info[TAG] = value
            out.write(row)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('merged'); p.add_argument('output'); p.add_argument('--native')
    p.add_argument('--par-beds', nargs='*', default=[])
    annotate(**vars(p.parse_args()))
