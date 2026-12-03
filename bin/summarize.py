#!/usr/bin/env python3
import csv
import json
from pathlib import Path


def main() -> None:
    rows = []
    detailed: dict = {}
    for path in sorted(Path('.').glob('metrics*/*.json')):
        row = json.loads(path.read_text())
        detailed[row['tool']] = {'strata': row.get('strata', {}), 'xy_evaluation': row.get('xy_evaluation', {})}
        row.pop('strata', None)
        detailed[row['tool']]['native_source_counts'] = row.pop('native_source_counts', {})
        row.pop('xy_evaluation', None)
        for state in ('consistent_assumed_ref', 'violation_assumed_ref'):
            row.setdefault(state, 0)
        combined = row['evaluable'] + row['consistent_assumed_ref'] + row['violation_assumed_ref']
        row['evaluable_with_assumed_ref'] = combined
        row['consistency_rate_with_assumed_ref'] = (row['consistent'] + row['consistent_assumed_ref']) / combined if combined else None
        detailed[row['tool']]['inheritance'] = {key: row[key] for key in (
            'consistent', 'violation', 'consistent_assumed_ref', 'violation_assumed_ref',
            'evaluable', 'consistency_rate', 'evaluable_with_assumed_ref', 'consistency_rate_with_assumed_ref',
        )}
        rows.append(row)
    if not rows:
        raise ValueError('No metrics produced')
    rows.sort(key=lambda row: row['tool'])
    with open('summary.tsv', 'w') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows([{k: 'NA' if v is None else v for k, v in row.items()} for row in rows])
    Path('summary.details.json').write_text(json.dumps(detailed, indent=2) + '\n')


if __name__ == '__main__':
    main()
