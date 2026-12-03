"""Adapt only emitted VBT child records with unique diploid PAR source evidence."""
from collections import Counter
from typing import Any

import pysam
from xy_inheritance import XYRegions, xy_status


def key(rec: Any) -> tuple:
    return rec.contig, rec.start, rec.stop, rec.alleles


def par_decisions(child: Any, original: str, regions: XYRegions, sex: str,
                  masked: bool) -> dict:
    if not original or not masked or sex not in ('female', 'male') or not regions.intervals:
        return {}
    candidates: Counter = Counter()
    child_gts: dict = {}
    with pysam.VariantFile(child) as native:
        for rec in native:
            if regions.classify(rec) not in ('X_PAR', 'X_PAR1', 'X_PAR2'):
                continue
            k = key(rec)
            candidates[k] += 1
            if rec.info.get('XY_REGION') in ('X_PAR', 'X_PAR1', 'X_PAR2') and rec.info.get('XY_REASON') in ('pass', 'mendelian_violation', 'required_gt_missing'):
                child_gts[k] = rec.samples['child'].get('GT')
    if not child_gts:
        return {}
    decisions: dict = {}
    seen: set = set()
    with pysam.VariantFile(original) as merged:
        for rec in merged:
            k = key(rec)
            if k not in child_gts or candidates[k] != 1:
                continue
            if k in seen:
                decisions.pop(k, None)
                continue
            seen.add(k)
            proof = rec.info.get('TRIO_MISSING_PROOF') if 'TRIO_MISSING_PROOF' in rec.info else None
            if proof not in ('mother:no_record', 'father:no_record', 'mother:no_call', 'father:no_call'):
                continue
            parent, reason = proof.split(':')
            roles = ('mother', 'father', 'child')
            gts = [rec.samples[r].get('GT') for r in roles]
            i = roles.index(parent)
            if gts[i] != (None, None) or any(not gt or len(gt) != 2 or any(a is None or not 0 <= a < len(rec.alleles) for a in gt) for j, gt in enumerate(gts) if j != i):
                continue
            native_gt = child_gts[k]
            if not native_gt or None in native_gt or sorted(native_gt) != sorted(gts[2]):
                continue
            gts[i] = (0, 0)
            status, _, _ = xy_status(rec, gts, sex, regions, masked)
            if status in ('consistent', 'violation'):
                decisions[k] = (status + '_assumed_ref', parent, reason)
    return decisions
