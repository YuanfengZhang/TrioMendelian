# TrioMendelian

TrioMendelian checks whether a child's whole-genome variant calls are compatible with inheritance from the mother and father. Give it three single-sample VCFs and the reference FASTA used to call them. It reports which calls each method could assess, which violated its inheritance rules, and why other calls were left out.

Both routes split multiallelic records with `bcftools norm -m -any`: after `pre.py` for small variants and before size filtering and PHAB for structural variants. This step does not left-align, atomize or deduplicate records.

![Workflow map showing the small-variant and structural-variant branches](docs/images/triomendelian_metro_map_animated.svg)

## Analysis routes

| Input | How the trio is compared |
| --- | --- |
| Small variants (`sm`) | Normalize calls against the reference. VBT compares haplotypes; bcftools mendelian2 and RTG mendelian assess merged trio records. |
| Structural variants (`sv`) | Harmonize sequence-resolved insertions and deletions with Truvari phab. Cluster the harmonized calls with SURVIVOR, Jasmine, or both, then assess inheritance separately for each merger. |

Either route can report counts by BED region. Methods can assess different records, so compare the number evaluable as well as the consistency rate. A violation is not proof of a de novo mutation.

## Try the pipeline

Install Nextflow 25.10 or later and Docker, then [build the runtime image](docker/triomendelian/README.md). Run the bundled small-variant trio from the repository root:

```bash
nextflow run main.nf -profile test,docker --outdir results/test-sm
```

Open `results/test-sm/summary.tsv` for one row per evaluator. The synthetic trio tests the workflow, not whole-genome performance or clinical accuracy.

- [Usage](docs/usage.md): run your own trio or a samplesheet, select tools, and configure sex chromosomes or BED strata.
- [Output](docs/output.md): locate annotated calls, check exclusions, and interpret the denominators.
- [Citations](CITATIONS.md): cite Nextflow and the software used for your analysis.
