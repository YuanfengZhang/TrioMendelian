# TrioMendelian: Output

Start with `summary.tsv` in the analysis output directory. Each row describes one small variant evaluator or structural variant merger. For a single trio, the output directory is `--outdir` (default: `results`); for a samplesheet, open the directory specified in each row.

## Read the summary

| File | Contents |
| --- | --- |
| `summary.tsv` | Record counts by status, evaluable fraction, and Mendelian consistency rate. |
| `summary.md` | Human-readable summary of counts and rates. |
| `summary.details.json` | Per-method breakdowns, including sex chromosome regions and source counts where available. |

Read the evaluable fraction alongside the consistency rate. The fraction measures how many records could be assessed; the rate is `consistent / (consistent + violation)`. A zero denominator gives `NA` or `null`, not zero consistency. Missing genotypes can reduce the evaluable fraction, particularly with variant-only VCFs.

For example, 90 consistent, 10 violations and 100 not evaluable (with no unsupported records) gives a consistency rate of 0.90 but an evaluable fraction of only 0.50. Do not sum counts across methods.

## Trace small-variant results to their calls

`sm/<tool>/` contains the indexed `trio.annotated.vcf.gz`, scalar metrics in `metrics.tsv`, detailed counts in `metrics.json`, and native tool outputs in `native/`. Bcftools and RTG assess joint trio records. VBT compares haplotypes: genotype recovery for autosomal annotations requires an exact chromosome, position, REF and ALT match to a joint record. Unmatched records are not evaluable. For VBT, the annotated trio VCF contains autosomal calls only. Its metrics also count child-source X/Y records; inspect the separate family-member X/Y VCFs in `native/` for those calls.

## Inspect structural-variant clusters

`sv/<merger>/python/` contains the indexed annotated trio VCF and TSV and JSON metrics. `sv/<merger>/native/` contains the merger output. Consistency describes inheritance of the merged cluster allele: nearby events can cluster without having identical sequences. A sample absent from a cluster has a missing genotype, not a confirmed reference genotype. A violation alone does not establish a de novo event.

## VCF annotations

| INFO field | Meaning |
| --- | --- |
| `MC_STATUS` | `consistent`, `violation`, `not_evaluable`, or `unsupported`. Only the first two enter the consistency rate. |
| `MC_REASON` | Reason for the classification, such as a missing genotype or unexpected ploidy. |
| `MC_TOOL` | Evaluator or merger associated with the call. |

## Preprocessing and run information

- `preprocess/`: prepared inputs and sample-name mapping. `sm/merged/` contains the merged trio input when required by the selected evaluator.
- `sv/preprocess/`: joint phab output, `*.unsupported.vcf.gz` files, and per-sample exclusion counts. Inspect `unsupported.metrics.json` for exclusions before merging; these are distinct from status counts in the annotated cluster VCF. `phab.vcf.gz` holds the joint harmonized calls and `phab.split.metrics.json` describes the split by sample.
- `pipeline_info/run_parameters.json` and `pipeline_info/versions.yml`: analysis settings and software versions for the trio.
- `pipeline_info/trace.tsv`, `report.html`, and `timeline.html`: Nextflow execution reports under the command-line `--outdir`. A batch produces one set of execution reports for the session.

## Optional BED counts

When the input is a BED manifest, the shared LZ4 index is published once under the command-line `--outdir` as `stratification/regions.parquet`. See [Usage](usage.md) for how to reuse it.

Each tool publishes `stratification.tsv` beside `metrics.json` (including the `python/` subdirectory for SV). Labels retain manifest order, including zero-hit labels. A record contributes once to each matching label, regardless of overlapping intervals or how many alternate alleles match. Counts across labels are not necessarily additive. VBT includes native **child** XY records as well as annotated autosomal records, but not parental XY records.

Sequence alleles use the affected reference span after trimming shared suffix and prefix. A pure insertion requires the same label to cover both reference bases flanking the breakpoint: insertions outside the first or last reference base cannot match. Symbolic alleles use the local REF/END span; breakends use their local REF span, not the remote mate. A covering BED recovers whole-analysis counts when every record has an eligible span.

`total` sums `consistent`, `violation`, `not_evaluable` and `unsupported`. `evaluable` is `consistent + violation`; `evaluable_fraction` is `evaluable / total`, and `consistency_rate` is `consistent / evaluable`. A zero denominator produces `NA`.
