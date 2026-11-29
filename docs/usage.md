# TrioMendelian: Usage

## Inputs

Provide one single-sample VCF per family member, uncompressed or bgzip-compressed, and a FASTA for the assembly used to call all three samples. Input VCF indexes are optional. Contigs absent from the FASTA are dropped; a mismatched REF allele stops the run. An absent genotype is not evidence for a reference call.

## Running one trio

From the repository root, use Nextflow 25.10 or later with Docker. [Build the evaluator image](containers.md) before running small variant analysis.

```bash
nextflow run main.nf -profile docker \
  --mother inputs/mother.vcf.gz --father inputs/father.vcf.gz \
  --child inputs/child.vcf.gz --fasta reference.fa --outdir results/family-a
```

Small variant analysis is the default. For structural variant VCFs, use the same command with `--type sv`. To restrict the analysis to an interval, use `--regions chr1:10000-20000` with a contig name from your reference.

## Samplesheet input

Use `--input` to run multiple analyses with one reference. Supply all six columns, with one row per trio and analysis type:

```csv
child,mother,father,child_gender,type,outdir
inputs/a.child.vcf.gz,inputs/a.mother.vcf.gz,inputs/a.father.vcf.gz,female,sm,analyses/a-sm
inputs/b.child.vcf.gz,inputs/b.mother.vcf.gz,inputs/b.father.vcf.gz,male,sv,analyses/b-sv
```

```bash
nextflow run main.nf -profile docker --input samples.csv --fasta reference.fa --outdir reports
```

VCF paths and result directories in the CSV are relative to the samplesheet. Give each row a distinct, non-nested result directory. In batch mode, `--outdir` selects the directory for Nextflow execution reports only; it is relative to the launch directory and does not prefix row paths. Do not combine a samplesheet with direct trio inputs, `--type`, `--child-sex`, or the single-trio `test` profile. Tool selections and reference settings apply across rows. A runnable [example samplesheet](../assets/samples.csv) uses `tests/data/reference.fa`.

## Analysis options

- **Small variants:** `--sm-tools` accepts a comma-separated subset of `vbt,bcftools,rtgtools`; all three run by default. VBT assesses haplotypes, while bcftools and RTG assess record-level inheritance. Interpret rates within each method.
- **Structural variants:** `--sv-merge` accepts `survivor`, `jasmine`, or both (default). Truvari phab harmonizes sequence-resolved insertions and deletions from `--sv-min-size` to `--sv-max-size` (defaults: 50 and 50000 bp). Symbolic alleles and breakends are excluded. `--phab-align` selects `mafft` (default), `poa`, or `wfa`. The aligner can change allele representation; `--sv-distance` (default: 1000 bp) controls how closely events must lie to be considered for merging.
- **Tool-specific options:** Pass additional flags as one quoted value, for example `--phab-args '--buffer 50'`. Changing the buffer changes harmonization regions. See the [parameter schema](../nextflow_schema.json) for available options.

## Sex chromosome analysis

Set `--child-sex male` or `--child-sex female` (`child_gender` in the samplesheet) and supply `--par-dir` with assembly-matched BED files for X-PAR, X-nonPAR, Y-PAR, and Y-nonPAR. Without a known child sex or region definitions, X/Y calls are not evaluable. Use `unknown` when child sex is unavailable.

Set `--ypar-masked true` only if calls were made with Y-PAR masking and diploid X-PAR calling. This declaration enables X-PAR evaluation; it does not mask the reference. Y-PAR is always excluded. Without the declaration, eligible nonPAR calls can still be evaluated. In batch mode the declaration applies to every row.

### Count variants by BED region

Pass `--stratification strata.tsv` to add one region report per selected tool and trio. Omit this option to skip index preparation and counting. `--stratification-workers N` defaults to 1; parallel counting cannot exceed the task CPU allocation or the number of available contigs.

The manifest is UTF-8 text with no header: one unique, nonempty label, a literal tab, and a plain or gzip-compressed BED path per line. Relative paths resolve against the manifest directory, not the launch directory. Absolute paths are also accepted. For example:

```text
coding	beds/coding.bed.gz
benchmark	beds/benchmark.bed
```

BED coordinates are zero-based, half-open; contig names must match the VCF exactly. BEDs can be unsorted, have extra columns or contain no intervals. Blank lines and `#` comments in BEDs are ignored. Intervals must have a nonnegative start and an end greater than the start. The pipeline validates and merges intervals separately for each label before analysis starts. With `-resume`, changes to BED contents invalidate preparation even if file size and timestamp are unchanged.
