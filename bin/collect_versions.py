#!/usr/bin/env python3
"""Combine generated single-task YAML blocks without duplicate process keys."""
import argparse
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', required=True)
    parser.add_argument('--pipeline', required=True)
    parser.add_argument('inputs', nargs='+', type=Path)
    args = parser.parse_args()
    records: dict[str, str] = {}
    for path in args.inputs:
        content = path.read_text().strip()
        key: str = json.loads(content.splitlines()[0].removesuffix(':'))
        if key in records and records[key] != content:
            raise ValueError(f'Conflicting version records for {key}')
        records[key] = content
    print(f'nextflow: {json.dumps(args.nextflow)}')
    print(f'pipeline: {json.dumps(args.pipeline)}')
    for key in sorted(records):
        print(records[key])


if __name__ == '__main__':
    main()
