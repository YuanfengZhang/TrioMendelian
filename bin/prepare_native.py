#!/usr/bin/env python3
"""Check native tool sample names and fix known metadata; record values are not modified."""
import argparse
import gzip
from pathlib import Path

ROLES = ['mother', 'father', 'child']


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--input', required=True)
    p.add_argument('--tool', required=True)
    p.add_argument('--output', required=True)
    args = p.parse_args()
    allowed = {
        'vbt': ['MOTHER', 'FATHER', 'CHILD'],
        'jasmine': ['0_mother', '1_father', '2_child'],
        'survivor': ROLES,
    }
    opener = gzip.open if args.input.endswith('.gz') else open
    seen = False
    with opener(args.input, 'rt') as source, open(args.output, 'w') as out:
        for line in source:
            if line.startswith('##INFO=<ID=END,'):
                line = line.replace('Type=String', 'Type=Integer')
            if line.startswith('#CHROM'):
                fields = line.rstrip('\n').split('\t')
                if fields[9:] not in [ROLES, allowed[args.tool]]:
                    raise ValueError(f'Unexpected {args.tool} sample names: {fields[9:]}')
                fields[9:] = ROLES
                line = '\t'.join(fields) + '\n'
                seen = True
            out.write(line)
    if not seen:
        raise ValueError('Native output has no VCF header')


if __name__ == '__main__':
    main()
