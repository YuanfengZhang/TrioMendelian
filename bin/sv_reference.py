"""Recover explicit reference calls for traceable SV clusters before scoring."""
import argparse
import re
from contextlib import ExitStack
from pathlib import Path

import pysam

ROLES = ('mother', 'father', 'child')


def member_ids(info: dict[str, str], samples: list[dict[str, str]], tool: str) -> list[str]:
    vec = info.get('SUPP_VEC', '')
    if not re.fullmatch('[01]{3}', vec):
        return []
    roles = [r for r, bit in zip(ROLES, vec) if bit == '1']
    if tool == 'jasmine':
        ids = info.get('IDLIST', '').split(',')
    else:
        # SURVIVOR can retain several CO entries but only one representative ID.
        ids = []
        for bit, sample in zip(vec, samples):
            if bit == '1':
                members = sample.get('ID', '').split(',')
                if len(members) != len(sample.get('CO', '').split(',')):
                    return []
                ids.extend(members)
    if (not all(re.fullmatch(r'(mother|father|child)_\d+', key) for key in ids)
            or len(set(ids)) != len(ids) or {k.split('_')[0] for k in ids} != set(roles)):
        return []
    return ids


def explicit(source: pysam.VariantFile, rec: pysam.VariantRecord, role: str) -> bool:
    if rec.contig not in source.header.contigs:
        return False
    covered = False
    # Left trimming can remove the shared insertion anchor. Recover it only if
    # bcftools recorded the original REF span, never from proximity alone.
    for raw in source.fetch(rec.contig, rec.start, rec.stop + 1):
        start, stop = raw.start, raw.stop
        original = raw.info.get('TRIO_ORIG') if 'TRIO_ORIG' in raw.info else None
        if original:
            chrom, pos, ref, *_ = original.split('|')
            if chrom == rec.contig:
                start, stop = int(pos) - 1, int(pos) - 1 + len(ref)
        if stop <= rec.start or start >= rec.stop:
            continue
        if (raw.samples[role].get('GT') != (0, 0) or not raw.alts or
                not all(re.fullmatch('[ACGTNacgtn]+', a) for a in raw.alleles)):
            return False
        covered |= start <= rec.start and stop >= rec.stop
    return covered


def restore(tool: str, native: Path, evidence: Path, output: Path) -> None:
    with ExitStack() as stack:
        inputs = {r: stack.enter_context(pysam.VariantFile(f'{r}.vcf.gz')) for r in ROLES}
        split = stack.enter_context(pysam.VariantFile(str(evidence)))
        # Index the same split stream enumerated by sv_split; one entry per ALT carrier.
        calls = {}
        for i, rec in enumerate(split):
            refs = {r: ('0|0' if rec.samples[r].phased else '0/0') for r in ROLES
                    if rec.samples[r].get('GT') == (0, 0) and explicit(inputs[r], rec, r)}
            for r in ROLES:
                if any(a is not None and a > 0 for a in rec.samples[r].get('GT', ())):
                    calls[f'{r}_{i}'] = (i, refs)
        src = stack.enter_context(native.open()); dst = stack.enter_context(output.open('w'))
        for line in src:
            if line.startswith('#CHROM'):
                dst.write('##INFO=<ID=SV_REF_VEC,Number=1,Type=String,Description="Explicit input and PHAB reference evidence restored in mother,father,child order">\n')
                dst.write('##INFO=<ID=SV_MIXED_MEMBERS,Number=0,Type=Flag,Description="Carrier roles have different source allele sets; exact transmission unresolved">\n')
            if line.startswith('#'):
                dst.write(line); continue
            x = line.rstrip('\n').split('\t'); info = dict(p.split('=', 1) for p in x[7].split(';') if '=' in p)
            fmt = x[8].split(':'); gt = fmt.index('GT'); values = [s.split(':') for s in x[9:]]
            ids = member_ids(info, [dict(zip(fmt, v)) for v in values], tool)
            if ids and all(k in calls for k in ids):
                rows = {calls[k][0]: calls[k][1] for k in ids}; flags = ['0'] * 3
                for j, r in enumerate(ROLES):
                    if (info['SUPP_VEC'][j] == '0' and values[j][gt] in ('.', './.', '.|.')
                            and all(r in refs for refs in rows.values())):
                        values[j][gt] = next(iter(rows.values()))[r] if len(rows) == 1 else '0/0'
                        flags[j] = '1'
                if '1' in flags:
                    x[7] += ';SV_REF_VEC=' + ''.join(flags)
                    sets = {frozenset(calls[k][0] for k in ids if k.startswith(r + '_')) for r in ROLES if any(k.startswith(r + '_') for k in ids)}
                    if len(sets) > 1:
                        x[7] += ';SV_MIXED_MEMBERS'
                    x[9:] = [':'.join(v) for v in values]
            dst.write('\t'.join(x) + '\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('tool'); p.add_argument('native', type=Path)
    p.add_argument('evidence', type=Path); p.add_argument('output', type=Path)
    args = p.parse_args(); restore(args.tool, args.native, args.evidence, args.output)
