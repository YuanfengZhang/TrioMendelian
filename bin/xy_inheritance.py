"""Sex chromosome inheritance rules based on explicit BED definitions."""

import gzip
import hashlib
from pathlib import Path
from typing import Any


class XYRegions:
    """Read the four BED classes, keep GIAB excluded gaps, do not infer complements."""

    def __init__(self, files: list[str]) -> None:
        self.intervals: dict[tuple[str, str], list[tuple[int, int]]] = {}
        self.sources: list[dict[str, str]] = []
        for name in files:
            path = Path(name)
            matches = [
                (chrom, region)
                for chrom in ('X', 'Y')
                for region in ('PAR', 'nonPAR')
                if path.name.endswith(f'chr{chrom}_{region}.bed')
                or path.name.endswith(f'chr{chrom}_{region}.bed.gz')
            ]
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
                        raise ValueError(f'Invalid BED chromosome: {name}: {line.strip()}')
                    start, end = int(fields[1]), int(fields[2])
                    if start < 0 or end <= start:
                        raise ValueError(f'Invalid BED interval: {name}: {line.strip()}')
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
            self.sources.append(
                {'file': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
            )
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
                    return region
                overlaps |= start < right and left < end
        return 'boundary_or_gap' if overlaps else 'uncovered'


def xy_status(rec: Any, gts: list[tuple], sex: str, regions: XYRegions) -> tuple[str, str, str]:
    """Check only members that participate in transmission; folding for computation does not change the output GT."""
    if not regions.intervals:
        return 'unsupported', 'xy_regions_unavailable', 'unclassified'
    if sex not in ('male', 'female'):
        return 'unsupported', 'child_gender_unknown', 'unclassified'
    region = regions.classify(rec)
    if region not in ('PAR', 'nonPAR'):
        return 'unsupported', f'xy_{region}', region
    chrom = rec.contig.removeprefix('chr')
    if chrom == 'Y' and sex == 'female' and region == 'nonPAR':
        return 'unsupported', 'female_Y_nonPAR', region
    required = [0, 1, 2]
    ploidies = [2, 2, 2]
    if region == 'nonPAR':
        if chrom == 'X' and sex == 'male':
            required, ploidies = [0, 2], [2, 1]
        elif chrom == 'X':
            ploidies = [2, 1, 2]
        else:
            required, ploidies = [1, 2], [1, 1]
    selected: list[tuple] = []
    for index, ploidy in zip(required, ploidies):
        gt = gts[index]
        if not gt or None in gt:
            return 'not_evaluable', 'missing_required_GT', region
        if ploidy == 1 and len(gt) == 2 and gt[0] == gt[1]:
            gt = (gt[0],)
        if len(gt) != ploidy:
            return 'unsupported', 'xy_ploidy_mismatch', region
        selected.append(gt)
    if region == 'PAR' or (chrom == 'X' and sex == 'female'):
        mother, father, child = selected
        good = any(sorted((a, b)) == sorted(child) for a in mother for b in father)
    else:
        parent, child = selected
        good = child[0] in parent
    return ('consistent' if good else 'violation'), f'{chrom}_{region}_transmission', region
