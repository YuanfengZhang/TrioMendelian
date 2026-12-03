"""Recover explicit reference calls for traceable SV clusters before scoring."""
import argparse
import re
from contextlib import ExitStack
from pathlib import Path

import pysam
from xy_inheritance import XYRegions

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
        for role, bit, sample in zip(ROLES, vec, samples):
            if bit == '1':
                members = sample.get('ID', '').split(',')
                coords = sample.get('CO', '').split(',')
                if (len(members) != len(coords) or any(c in ('', '.') for c in coords)
                        or any(not key.startswith(role + '_') for key in members)):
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
        # A verified original allele can be left-aligned to a different anchor.
        # The original REF span alone then misses the PHAB record, even though
        # the prepared and split records have the very same normalized allele.
        exact_normalized = (raw.start == rec.start and raw.alleles == rec.alleles
                            and len(rec.alts or ()) == 1)
        if not exact_normalized and (stop <= rec.start or start >= rec.stop):
            continue
        if (raw.samples[role].get('GT') != (0, 0) or not raw.alts or
                not all(re.fullmatch('[ACGTNacgtn]+', a) for a in raw.alleles)):
            return False
        covered |= exact_normalized or (start <= rec.start and stop >= rec.stop)
    return covered


def source_states(rec: pysam.VariantRecord, inputs: dict, raw: dict,
                  par: XYRegions) -> dict[str, str]:
    """Require a unique biallelic origin; do not infer through ambiguous realignment."""
    if len(rec.alts or ()) != 1:
        return {}
    def in_scope(start: int, stop: int) -> bool:
        if rec.contig.removeprefix('chr') == 'X':
            return any(a <= start and stop <= b for a, b in par.intervals.get(('X', 'PAR'), []))
        return rec.contig.removeprefix('chr') in {str(i) for i in range(1, 23)}
    if not in_scope(rec.start, rec.stop):
        return {}
    # First resolve the split allele to one normalized and one original span.
    key = (rec.pos, rec.ref, rec.alts[0]); origins = set(); prepared = {}
    for role in ROLES:
        if rec.contig not in inputs[role].header.contigs or rec.contig not in raw[role].header.contigs:
            return {}
        hits = list(inputs[role].fetch(rec.contig, rec.start, rec.stop + 1))
        relevant = []
        for hit in hits:
            origin = (hit.pos, hit.ref, ','.join(hit.alts or ()))
            if 'TRIO_ORIG' in hit.info:
                chrom, pos, ref, alt, *_ = hit.info['TRIO_ORIG'].split('|')
                if chrom != rec.contig:
                    return {}
                origin = (int(pos), ref, alt)
            normalized = (hit.pos, hit.ref, ','.join(hit.alts or ()))
            if key in (origin, normalized):
                if ',' in origin[2]:
                    return {}
                origins.add(origin); relevant.append(hit)
            elif hit.start < rec.stop or origin[0] - 1 < rec.stop <= origin[0] - 1 + len(origin[1]):
                return {}
        if len(relevant) > 1:
            return {}
        prepared[role] = relevant
    if len(origins) != 1:
        return {}
    pos, ref, alt = origins.pop(); left = min(pos - 1, rec.start); right = max(pos - 1 + len(ref), rec.stop)
    if not in_scope(left, right):
        return {}
    states = {}
    for role in ROLES:
        records = list(raw[role].fetch(rec.contig, left, right))
        if not records and not prepared[role]:
            states[role] = 'no_record'; continue
        if len(records) != 1 or not prepared[role]:
            return {}
        hit = records[0]; gt = next(iter(hit.samples.values())).get('GT')
        if ((hit.pos, hit.ref, hit.alts) != (pos, ref, (alt,)) or
                gt != prepared[role][0].samples[role].get('GT') or
                set(hit.filter) - {'PASS'}):
            return {}
        if gt == (None, None):
            states[role] = 'no_call'
        elif gt and len(gt) == 2 and all(a in (0, 1) for a in gt):
            states[role] = '/'.join(map(str, sorted(gt)))
        else:
            return {}
    return states


def restore(tool: str, native: Path, evidence: Path, output: Path, miss_as_ref: bool = False,
            par_beds: tuple = ()) -> None:
    with ExitStack() as stack:
        inputs = {r: stack.enter_context(pysam.VariantFile(f'{r}.vcf.gz')) for r in ROLES}
        raw = {r: stack.enter_context(pysam.VariantFile(f'{r}.raw.vcf.gz')) for r in ROLES} if miss_as_ref else {}
        par = XYRegions(par_beds); proofs = {}
        split = stack.enter_context(pysam.VariantFile(str(evidence)))
        # Index the same split stream enumerated by sv_split; one entry per ALT carrier.
        calls = {}
        for i, rec in enumerate(split):
            refs = {r: ('0|0' if rec.samples[r].phased else '0/0') for r in ROLES
                    if rec.samples[r].get('GT') == (0, 0) and explicit(inputs[r], rec, r)}
            if miss_as_ref:
                proofs[i] = source_states(rec, inputs, raw, par)
                for role, value in list(proofs[i].items()):
                    if '/' in value:
                        gt = rec.samples[role].get('GT') or ()
                        if None in gt or '/'.join(map(str, sorted(gt))) != value:
                            proofs[i] = {}; break
            for r in ROLES:
                if any(a is not None and a > 0 for a in rec.samples[r].get('GT', ())):
                    calls[f'{r}_{i}'] = (i, refs)
        src = stack.enter_context(native.open()); dst = stack.enter_context(output.open('w'))
        for line in src:
            if miss_as_ref and line.startswith('##INFO=<ID=TRIO_MISSING_PROOF,'):
                raise ValueError('Native SV result contains reserved TRIO_MISSING_PROOF')
            if line.startswith('#CHROM'):
                if miss_as_ref:
                    dst.write('##INFO=<ID=TRIO_MISSING_PROOF,Number=1,Type=String,Description="Verified missing parent and original source">\n')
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
                if miss_as_ref and len(rows) == 1:
                    states = proofs[next(iter(rows))]
                    absent = [r for r in states if states[r] in ('no_call', 'no_record')]
                    if len(absent) == 1 and absent[0] != 'child':
                        idx = ROLES.index(absent[0]); vec = info['SUPP_VEC']
                        def exact(j: int) -> bool:
                            gtval = values[j][gt].replace('|', '/').split('/')
                            return (vec[j] == '1' or flags[j] == '1') and '/'.join(sorted(gtval)) == states[ROLES[j]]
                        if vec[idx] == '0' and flags[idx] == '0' and all(exact(j) for j in range(3) if j != idx):
                            x[7] += ';TRIO_MISSING_PROOF=' + absent[0] + ':' + states[absent[0]]
            dst.write('\t'.join(x) + '\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('tool'); p.add_argument('native', type=Path)
    p.add_argument('evidence', type=Path); p.add_argument('output', type=Path)
    p.add_argument('--miss-as-ref', action='store_true')
    p.add_argument('--par-beds', nargs='*', default=[])
    restore(**vars(p.parse_args()))
