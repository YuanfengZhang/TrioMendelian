# Synthetic edge inputs

Regenerate with `scripts/make_edge_fixtures.py` after preparing module fixtures.
The X/Y VCF contains nine records testing uncovered coordinates, PAR inheritance,
a boundary-spanning deletion, haploid transmission, missing required GTs and
heterozygous pseudo-diploid calls. The two VCF copies use distinct staging names.
The PHAB BED repeats its first valid interval within the first chunk and exceeds
100 lines to exercise multiple chunks with one test CPU.
The mismatch FASTA changes the REF base at the first synthetic SM variant.
Empty VCFs exercise Jasmine's template-copy path without invoking Python.
