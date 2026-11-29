# TrioMendelian: Analysis methods

## Small variants

The pipeline checks REF alleles against the FASTA, normalizes variants, and assigns sample names by family role. VBT evaluates haplotypes. For its autosomal results, genotype recovery requires an exact chromosome, position, REF, and ALT match to the joint VCF; unmatched records are not evaluable. Bcftools mendelian2 and RTG mendelian use merged trio records and the pedigree. These methods need not assess the same number of records.

## Structural variants

Truvari phab harmonizes sequence-resolved insertions and deletions before the calls are split by sample and clustered by each selected merger. Inheritance is evaluated for each cluster. Splitting retains alternate calls; a sample without support for the cluster cannot be treated as a confirmed reference call.

See [usage](usage.md) for reference and sex chromosome settings and [output](output.md) for denominators and exclusions.
