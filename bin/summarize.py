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
        rows.append(row)
    if not rows:
        raise ValueError('No metrics produced')
    rows.sort(key=lambda row: row['tool'])
    with open('summary.tsv', 'w') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows([{k: 'NA' if v is None else v for k, v in row.items()} for row in rows])
    Path('summary.details.json').write_text(json.dumps(detailed, indent=2) + '\n')
    Path('summary.md').write_text(
        '# TrioMendelian\n\nMissing calls stay missing; the consistency rate denominator only includes evaluable records. Forked native SM annotations and independent merger-plus-Python SV evaluation are reported separately. Tool algorithms differ, so values across tools are not directly comparable. Region and exclusion reason strata remain in per-tool metrics.json.\n\n'
        + '\n'.join(
            f"- {r['tool']}: consistent={r['consistent']}, violation={r['violation']}, not_evaluable={r['not_evaluable']}, unsupported={r['unsupported']}, rate={r['consistency_rate']}"
            for r in rows
        )
        + '\n'
    )


if __name__ == '__main__':
    main()
