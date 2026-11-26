#!/usr/bin/env python3
"""Generate an empty trio VCF from a single-sample template, keeping the contig dictionary."""
import argparse
import pysam


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--template', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--jasmine-names', action='store_true')
    args = p.parse_args()
    vf = pysam.VariantFile(args.template)
    h = pysam.VariantHeader()
    for rec in vf.header.records:
        if rec.key != 'fileformat':
            h.add_record(rec)
    for role in (
        ['0_mother', '1_father', '2_child'] if args.jasmine_names else ['mother', 'father', 'child']
    ):
        h.add_sample(role)
    with pysam.VariantFile(args.output, 'wz' if args.output.endswith('.gz') else 'w', header=h):
        pass


if __name__ == '__main__':
    main()
