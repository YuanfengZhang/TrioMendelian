"""Explicit XY regions and independent sitewise oracle (not a native SM adapter)."""

import csv
import gzip
import hashlib
from pathlib import Path
from typing import Any

POLICY_VERSION = 'xy-native-v1'
REASONS = ('pass', 'mendelian_violation', 'unknown_child_sex', 'missing_region_resources',
           'unclassified_region', 'boundary_crossing', 'par_requires_ypar_masked',
           'y_par_excluded', 'female_y_nonpar', 'required_gt_missing', 'unexpected_ploidy',
           'haploid_heterozygous', 'all_required_reference', 'unsupported_variant', 'unsupported_replay')
UNSUPPORTED_REASONS = {'female_y_nonpar', 'unsupported_variant', 'unsupported_replay'}
REGIONS = {'X_PAR1', 'X_PAR2', 'X_PAR', 'X_nonPAR', 'Y_PAR1', 'Y_PAR2', 'Y_PAR',
           'Y_nonPAR', 'unclassified', 'autosome'}


class XYRegions:
    """Four explicit eligibility BEDs; optional canonical spans only name PARs."""

    def __init__(self, files: list[str]) -> None:
        self.intervals: dict[tuple[str, str], list[tuple[int, int]]] = {}
        self.canonical: dict[str, list[tuple[int, int, str]]] = {}
        self.sources: list[dict[str, str]] = []
        for name in files:
            path = Path(name)
            self.sources.append({'file': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
            if path.name == 'par_regions.tsv':
                with path.open() as source:
                    reader = csv.DictReader(source, delimiter='\t')
                    if reader.fieldnames != ['chrom', 'start', 'end', 'region']:
                        raise ValueError('par_regions.tsv requires chrom start end region header')
                    for row in reader:
                        chrom, label = row['chrom'].removeprefix('chr'), row['region']
                        start, end = int(row['start']), int(row['end'])
                        spans = self.canonical.setdefault(chrom, [])
                        if chrom not in ('X', 'Y') or label not in ('PAR1', 'PAR2') or start < 0 or end <= start:
                            raise ValueError('Invalid canonical PAR span')
                        if any(label == old or start < b and a < end for a, b, old in spans):
                            raise ValueError('Duplicate or overlapping canonical PAR spans')
                        spans.append((start, end, label))
                continue
            matches = [(c, r) for c in ('X', 'Y') for r in ('PAR', 'nonPAR')
                       if path.name.endswith(f'chr{c}_{r}.bed') or path.name.endswith(f'chr{c}_{r}.bed.gz')]
            if len(matches) != 1 or matches[0] in self.intervals:
                raise ValueError(f'Ambiguous XY BED: {name}')
            key = matches[0]
            intervals: list[tuple[int, int]] = []
            opener = gzip.open if name.endswith('.gz') else open
            with opener(path, 'rt') as source:
                for line in source:
                    if not line.strip() or line.startswith(('#', 'track', 'browser')):
                        continue
                    fields = line.split()
                    if len(fields) < 3 or fields[0].removeprefix('chr') != key[0]:
                        raise ValueError(f'Invalid BED chromosome: {name}')
                    start, end = int(fields[1]), int(fields[2])
                    if start < 0 or end <= start:
                        raise ValueError(f'Invalid BED interval: {name}')
                    intervals.append((start, end))
            merged: list[tuple[int, int]] = []
            for start, end in sorted(intervals):
                if merged and start < merged[-1][1]:
                    raise ValueError(f'Overlapping BED intervals: {name}')
                if merged and start == merged[-1][1]:
                    merged[-1] = (merged[-1][0], end)
                else:
                    merged.append((start, end))
            if not merged:
                raise ValueError(f'Empty XY BED: {name}')
            self.intervals[key] = merged
        if files and len(self.intervals) != 4:
            raise ValueError('XY evaluation requires X/Y PAR and nonPAR BEDs')
        for chrom in ('X', 'Y'):
            for a, b in self.intervals.get((chrom, 'PAR'), []):
                if any(a < d and c < b for c, d in self.intervals.get((chrom, 'nonPAR'), [])):
                    raise ValueError(f'PAR/nonPAR overlap on {chrom}')

    def classify(self, rec: Any) -> str:
        chrom = rec.contig.removeprefix('chr')
        start, end = rec.start, rec.stop
        if rec.alts and all(not a.startswith('<') and len(a) > len(rec.ref) for a in rec.alts):
            end = start + 1
        overlaps = False
        for region in ('PAR', 'nonPAR'):
            for left, right in self.intervals.get((chrom, region), []):
                if left <= start and end <= right:
                    if region == 'PAR':
                        for a, b, label in self.canonical.get(chrom, []):
                            if a <= start and end <= b:
                                return f'{chrom}_{label}'
                    return f'{chrom}_{region}'
                overlaps |= start < right and left < end
        return 'boundary_crossing' if overlaps else 'unclassified'


def xy_status(rec: Any, gts: list[tuple], sex: str, regions: XYRegions,
              ypar_masked: bool = False) -> tuple[str, str, str]:
    """Required-only transmission; pseudo-diploid folding never changes output GT."""
    def excluded(reason: str, region: str = 'unclassified') -> tuple[str, str, str]:
        return ('unsupported' if reason in UNSUPPORTED_REASONS else 'not_evaluable', reason, region)
    if sex not in ('male', 'female'):
        return excluded('unknown_child_sex')
    if not regions.intervals:
        return excluded('missing_region_resources')
    region = regions.classify(rec)
    if region == 'boundary_crossing':
        return excluded('boundary_crossing')
    if region == 'unclassified':
        return excluded('unclassified_region')
    chrom = rec.contig.removeprefix('chr')
    par = '_PAR' in region
    if chrom == 'Y' and par:
        return excluded('y_par_excluded', region)
    if par and not ypar_masked:
        return excluded('par_requires_ypar_masked', region)
    if chrom == 'Y' and sex == 'female':
        return excluded('female_y_nonpar', region)
    if not rec.alts or any(a == '*' or a.startswith('<') or '[' in a or ']' in a for a in rec.alts):
        return excluded('unsupported_variant', region)
    required, ploidies = [0, 1, 2], [2, 2, 2]
    if not par:
        if chrom == 'X' and sex == 'male':
            required, ploidies = [0, 2], [2, 1]
        elif chrom == 'X':
            ploidies = [2, 1, 2]
        else:
            required, ploidies = [1, 2], [1, 1]
    selected = [gts[i] for i in required]
    if any(not gt or None in gt for gt in selected):
        return excluded('required_gt_missing', region)
    if any(p == 1 and len(gt) == 2 and gt[0] != gt[1] for gt, p in zip(selected, ploidies)):
        return excluded('haploid_heterozygous', region)
    selected = [(gt[0],) if p == 1 and len(gt) == 2 and gt[0] == gt[1] else gt
                for gt, p in zip(selected, ploidies)]
    if any(len(gt) != p for gt, p in zip(selected, ploidies)):
        return excluded('unexpected_ploidy', region)
    if not any(a > 0 for gt in selected for a in gt):
        return excluded('all_required_reference', region)
    if par or chrom == 'X' and sex == 'female':
        mother, father, child = selected
        good = any(sorted((a, b)) == sorted(child) for a in mother for b in father)
    else:
        parent, child = selected
        good = child[0] in parent
    return ('consistent', 'pass', region) if good else ('violation', 'mendelian_violation', region)
