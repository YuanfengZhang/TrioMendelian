#!/usr/bin/env python3
import csv
import json
from pathlib import Path


def main() -> None:
    rows = []
    for path in sorted(Path('.').glob('metrics*/*.json')):
        row = json.loads(path.read_text())
        row.pop('strata', None)
        row.pop('xy_evaluation', None)
        rows.append(row)
    if not rows:
        raise ValueError('No metrics produced')
    rows.sort(key=lambda row: row['tool'])
    with open('summary.tsv', 'w') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows([{k: 'NA' if v is None else v for k, v in row.items()} for row in rows])
    Path('summary.md').write_text(
        '# TrioAnalysis\n\nMissing calls stay missing; the consistency rate denominator only includes evaluable records. The native tools use different semantics, so values across tools are not directly comparable.\n\n'
        + '\n'.join(
            f"- {r['tool']}: consistent={r['consistent']}, violation={r['violation']}, not_evaluable={r['not_evaluable']}, unsupported={r['unsupported']}, rate={r['consistency_rate']}"
            for r in rows
        )
        + '\n'
    )


if __name__ == '__main__':
    main()
