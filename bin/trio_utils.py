#!/usr/bin/env python3
"""Trio VCF preparation, native result adaptation, and basic Mendelian evaluation."""
import argparse
import collections
import csv
import json
import pathlib
import re
from typing import Any
import pysam
from xy_inheritance import XYRegions, xy_status, POLICY_VERSION, REASONS, REGIONS, UNSUPPORTED_REASONS

ROLES = ('mother', 'father', 'child')
STATES = ('consistent', 'violation', 'not_evaluable', 'unsupported')


def basic_status(chrom: str, gts: list[tuple], sex: str) -> tuple[str, str]:
    if any(not gt or None in gt for gt in gts):
        return 'not_evaluable', 'missing_GT'
    chrom = chrom.removeprefix('chr')
    if chrom not in [str(i) for i in range(1, 23)]:
        # The basic evaluator is conservative: sex chromosomes require explicit PAR information.
        return 'unsupported', 'sex_or_noncanonical_contig'
    if any(len(gt) != 2 for gt in gts):
        return 'unsupported', 'non_diploid'
    m, f, c = gts
    good = any(sorted((x, y)) == sorted(c) for x in m for y in f)
    return ('consistent', 'transmission') if good else ('violation', 'transmission')


def add_header(header: Any) -> Any:
    h = header.copy()
    for key, desc in [
        ('MC_STATUS', 'Common Mendelian status'),
        ('MC_REASON', 'Reason for status'),
        ('MC_TOOL', 'Native analysis tool'),
    ]:
        if key not in h.info:
            h.info.add(key, 1, 'String', desc)
    return h


def key(rec: Any) -> tuple:
    return rec.contig, rec.pos, rec.ref, tuple(rec.alts or ())


def native_status(rec: Any) -> tuple[str, str, str]:
    """Consume explicit annotations; missing native labels never imply consistency."""
    values = [rec.info[name] if name in rec.info else None for name in ('XY_STATUS', 'XY_REASON', 'XY_REGION')]
    if any(value is None for value in values):
        return 'not_evaluable', 'native_annotation_absent', 'unclassified'
    state, reason, region = values
    if state not in STATES or reason not in REASONS or region not in REGIONS:
        raise ValueError(f'Invalid native XY contract at {rec.contig}:{rec.pos}: {values}')
    expected = ('consistent' if reason == 'pass' else 'violation' if reason == 'mendelian_violation'
                else 'unsupported' if reason in UNSUPPORTED_REASONS else 'not_evaluable')
    if state != expected:
        raise ValueError(f'Conflicting native XY status/reason: {values}')
    return state, reason, region


def evaluate(args: Any) -> None:
    args.ypar_masked = getattr(args, 'ypar_masked', False)
    source = pysam.VariantFile(args.input)
    if set(source.header.samples) != set(ROLES):
        raise ValueError(f'Expected three role samples, got {list(source.header.samples)}')
    h = add_header(source.header)
    # Only SV uses the independent Python evaluator. SM is native output consumption.
    xy_enabled = args.tool in ('survivor', 'jasmine')
    regions = XYRegions(getattr(args, 'par_beds', []) or [])
    if args.ypar_masked and not regions.intervals:
        raise ValueError('--ypar-masked requires complete XY resources')
    original: dict[tuple, list[tuple]] = {}
    if args.original and args.tool == 'vbt':
        with pysam.VariantFile(args.original) as vf:
            original = {key(r): [r.samples[role].get('GT', ()) for role in ROLES] for r in vf}
    counts: collections.Counter = collections.Counter()
    strata: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    with pysam.VariantFile(args.output, 'wz', header=h) as out:
        for rec in source:
            rec.translate(h)
            gts = [rec.samples[s].get('GT', ()) for s in ROLES]
            if args.tool in ('survivor', 'jasmine'):
                vec = str(rec.info.get('SUPP_VEC', ''))
                if len(vec) != 3 or set(vec) - {'0', '1'}:
                    raise ValueError('Missing or invalid three-sample SUPP_VEC')
                for i, role in enumerate(ROLES):
                    if vec[i] == '0':
                        rec.samples[role]['GT'] = (None, None)
                gts = [rec.samples[s].get('GT', ()) for s in ROLES]
            state, reason = basic_status(rec.contig, gts, args.sex)
            is_xy = rec.contig.removeprefix('chr') in ('X', 'Y')
            if is_xy and args.tool == 'vbt' and getattr(args, 'native_xy_dir', None):
                raise ValueError('VBT legacy trio stream must exclude XY; consume native source outputs')
            if is_xy and args.tool in ('vbt', 'bcftools', 'rtgtools'):
                state, reason, region = native_status(rec)
            elif is_xy:
                state, reason, region = xy_status(rec, gts, args.sex, regions, args.ypar_masked)
            else:
                region = 'autosome'
                # Preserve the pre-policy autosomal adapter behavior.
                if args.tool == 'vbt':
                    orig = original.get(key(rec))
                    if orig is None:
                        state, reason = 'not_evaluable', 'representation_not_exactly_mappable'
                    else:
                        for role, gt in zip(ROLES, orig):
                            rec.samples[role]['GT'] = gt
                        state, reason = basic_status(rec.contig, orig, args.sex)
                        if state in ('consistent', 'violation'):
                            state = {1: 'consistent', 2: 'violation'}.get(rec.info.get('MD', 0), 'not_evaluable')
                            reason = 'native_MD'
                elif args.tool == 'bcftools' and state in ('consistent', 'violation'):
                    if 'MERR' not in rec.info:
                        state, reason = 'not_evaluable', 'native_annotation_absent'
                    else:
                        state, reason = ('violation' if rec.info['MERR'] else 'consistent'), 'native_MERR'
                elif args.tool == 'rtgtools' and state in ('consistent', 'violation'):
                    if any('MCP' in rec.samples[role] and rec.samples[role]['MCP'] for role in ROLES):
                        state, reason = 'unsupported', 'native_ploidy_mismatch'
                    elif 'MCU' in rec.info:
                        state, reason = 'not_evaluable', 'native_MCU'
                    else:
                        state, reason = ('violation' if 'MCV' in rec.info else 'consistent'), 'native_MCV'
            strata[f'region:{region}'][state] += 1
            strata[f'reason:{reason}'][state] += 1
            rec.info['MC_STATUS'], rec.info['MC_REASON'], rec.info['MC_TOOL'] = (
                state,
                reason,
                args.tool,
            )
            counts[state] += 1
            strata[rec.contig][state] += 1
            category = (
                str(rec.info['SVTYPE'])
                if 'SVTYPE' in rec.info
                else (
                    'SNV' if all(len(a) == len(rec.ref) == 1 for a in (rec.alts or ())) else 'INDEL'
                )
            )
            strata[f'type:{category}'][state] += 1
            out.write(rec)
    pysam.tabix_index(args.output, preset='vcf', force=True)
    native_sources: dict = {}
    if args.tool == 'vbt' and getattr(args, 'native_xy_dir', None):
        directory = pathlib.Path(args.native_xy_dir)
        summaries = list(directory.glob('*_xy_summary.tsv'))
        if len(summaries) != 1:
            raise ValueError('VBT requires one native XY source summary')
        observed: collections.Counter = collections.Counter()
        for role in ROLES:
            files = list(directory.glob(f'*_{role}_xy.vcf'))
            if len(files) != 1:
                raise ValueError(f'VBT requires one {role} XY source VCF')
            source_counts: collections.Counter = collections.Counter()
            seen: set[str] = set()
            with pysam.VariantFile(files[0]) as native:
                for record in native:
                    state, reason, region = native_status(record)
                    source_id = record.info.get('XY_SOURCE_ID') if 'XY_SOURCE_ID' in record.info else None
                    if not source_id or not re.fullmatch(role + r':[1-9][0-9]*', str(source_id)) or source_id in seen:
                        raise ValueError('VBT native source IDs must be unique and role-qualified')
                    seen.add(source_id)
                    source_counts[state] += 1
                    observed[(role, region, state, reason)] += 1
                    if role == 'child':
                        counts[state] += 1
                        strata[f'region:{region}'][state] += 1
                        strata[f'reason:{reason}'][state] += 1
                        strata[record.contig][state] += 1
            native_sources[role] = dict(source_counts)
        reported: collections.Counter = collections.Counter()
        with summaries[0].open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if reader.fieldnames != ['source', 'region', 'status', 'reason', 'records']:
                raise ValueError('Invalid native VBT XY summary header')
            for row in reader:
                count = int(row['records'])
                if count < 0 or row['source'] not in ROLES:
                    raise ValueError('Invalid native VBT source count')
                reported[(row['source'], row['region'], row['status'], row['reason'])] += count
        if reported != observed:
            raise ValueError('Native VBT XY summary/source annotation counts differ')
    n = sum(counts.values())
    denom = counts['consistent'] + counts['violation']
    result = {
        'tool': args.tool,
        'total': n,
        **{s: counts[s] for s in STATES},
        'evaluable': denom,
        'consistency_rate': counts['consistent'] / denom if denom else None,
        'evaluable_fraction': denom / n if n else None,
        'missing_policy': 'preserve',
        'evaluation_method': 'independent_python_sitewise_after_sv_merge' if xy_enabled else 'forked_native_annotations',
        'policy_version': POLICY_VERSION,
        'native_source_counts': native_sources,
        'count_unit': 'autosomal_adapter_records_plus_native_child_xy_source_records' if native_sources else 'records',
        'strata': {k: dict(v) for k, v in strata.items()},
    }
    result['xy_evaluation'] = {
        'enabled': bool(regions.intervals) and args.sex in ('male', 'female'),
        'child_sex': args.sex,
        'ypar_masked_declaration': args.ypar_masked,
        'method': 'python_sv' if xy_enabled else 'native_fields_only',
        'beds': regions.sources,
        'coordinate_policy': 'full_reference_span; insertion_anchor; no_XY_remapping',
    }
    pathlib.Path('metrics.json').write_text(json.dumps(result, indent=2) + '\n')
    flat = {k: v for k, v in result.items() if k not in ('strata', 'xy_evaluation', 'native_source_counts')}
    pathlib.Path('metrics.tsv').write_text(
        '\t'.join(flat)
        + '\n'
        + '\t'.join('NA' if v is None else str(v) for v in flat.values())
        + '\n'
    )


def sv_prepare(args: Any) -> None:
    intervals: list[tuple[str, int, int]] = []
    fasta = pysam.FastaFile(args.reference)
    for role, name in zip(ROLES, args.inputs):
        vf = pysam.VariantFile(name)
        h = add_header(vf.header)
        for field, num, typ, desc in [
            ('SVTYPE', 1, 'String', 'SV type'),
            ('SVLEN', 1, 'Integer', 'SV length'),
        ]:
            if field not in h.info:
                h.info.add(field, num, typ, desc)
        with pysam.VariantFile(
            f'{role}.supported.vcf.gz', 'wz', header=h
        ) as out, pysam.VariantFile(f'{role}.unsupported.vcf.gz', 'wz', header=h) as bad:
            for i, rec in enumerate(vf):
                rec.translate(h)
                alts = rec.alts or ()
                valid = (
                    len(alts) == 1
                    and re.fullmatch('[ACGTNacgtn]+', rec.ref)
                    and re.fullmatch('[ACGTNacgtn]+', alts[0])
                )
                size = abs(len(alts[0]) - len(rec.ref)) if valid else 0
                if not valid or not args.min_size <= size <= args.max_size:
                    rec.info['MC_STATUS'] = 'unsupported'
                    rec.info['MC_REASON'] = 'symbolic_breakend_or_size'
                    rec.info['MC_TOOL'] = 'phab'
                    bad.write(rec)
                    continue
                rec.id = f'{role}_{i}'
                rec.info['SVTYPE'] = 'INS' if len(alts[0]) > len(rec.ref) else 'DEL'
                rec.info['SVLEN'] = len(alts[0]) - len(rec.ref)
                out.write(rec)
                intervals.append(
                    (
                        rec.contig,
                        max(0, rec.start - 100),
                        min(fasta.get_reference_length(rec.contig), rec.stop + 100),
                    )
                )
        pysam.tabix_index(f'{role}.supported.vcf.gz', preset='vcf', force=True)
        pysam.tabix_index(f'{role}.unsupported.vcf.gz', preset='vcf', force=True)
    merged: list[list] = []
    order = {c: i for i, c in enumerate(fasta.references)}
    for chrom, start, end in sorted(intervals, key=lambda x: (order[x[0]], x[1])):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([chrom, start, end])
    pathlib.Path('phab.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c, s, e in merged))
    pathlib.Path('unsupported.metrics.json').write_text(
        json.dumps(
            {r: sum(1 for _ in pysam.VariantFile(f'{r}.unsupported.vcf.gz')) for r in ROLES},
            indent=2,
        )
    )


def sv_split(args: Any) -> None:
    split_counts: dict[str, dict[str, int]] = {}
    for role in ROLES:
        counts: collections.Counter = collections.Counter()
        subset = pysam.VariantFile(args.input)
        subset.subset_samples([role])
        h = subset.header.copy()
        for name, typ in [('SVTYPE', 'String'), ('SVLEN', 'Integer')]:
            if name not in h.info:
                h.info.add(name, 1, typ, name)
        with pysam.VariantFile(f'{role}.vcf', 'w', header=h) as out:
            for i, rec in enumerate(subset):
                counts['phab_records'] += 1
                gt = rec.samples[role].get('GT', ())
                if not any(a is not None and a > 0 for a in gt):
                    counts['no_alternate_GT'] += 1
                    continue
                if len(rec.alts or ()) != 1:
                    raise ValueError(
                        'SV merger requires biallelic phab records; split with bcftools norm -m -any'
                    )
                size = len(rec.alts[0]) - len(rec.ref)
                if abs(size) < args.min_size:
                    counts['below_min_size'] += 1
                    continue
                rec.translate(h)
                rec.id = f'{role}_{i}'
                rec.info['SVTYPE'], rec.info['SVLEN'] = ('INS' if size > 0 else 'DEL'), size
                out.write(rec)
                counts['sent_to_merger'] += 1
        split_counts[role] = dict(counts)
    pathlib.Path('phab.split.metrics.json').write_text(json.dumps(split_counts, indent=2) + '\n')


def main() -> None:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='command', required=True)
    e = sub.add_parser('evaluate')
    e.add_argument('--input', required=True)
    e.add_argument('--output', default='trio.annotated.vcf.gz')
    e.add_argument('--tool', required=True)
    e.add_argument('--sex', default='unknown')
    e.add_argument('--original', help='Original VCF for legacy autosomal VBT mapping only; native XY GTs are preserved')
    e.add_argument('--ypar-masked', action='store_true')
    e.add_argument('--native-xy-dir', help='VBT per-source XY outputs and native summary directory')
    e.add_argument('--par-beds', nargs='*', default=[])
    s = sub.add_parser('sv-prepare')
    s.add_argument('--inputs', nargs=3, required=True)
    s.add_argument('--reference', required=True)
    s.add_argument('--min-size', type=int, default=50)
    s.add_argument('--max-size', type=int, default=50000)
    t = sub.add_parser('sv-split')
    t.add_argument('--input', required=True)
    t.add_argument('--min-size', type=int, default=50)
    args = p.parse_args()
    {'evaluate': evaluate, 'sv-prepare': sv_prepare, 'sv-split': sv_split}[args.command](args)


if __name__ == '__main__':
    main()
