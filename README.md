# TrioMendelian

## Introduction

TrioMendelian evaluates Mendelian consistency in whole-genome variant calls from a mother, father, and child. It takes three single-sample VCFs and a reference FASTA and produces annotated VCFs and a consistency report for each selected method.

![TrioMendelian workflow](docs/images/triomendelian_metro_map_animated.svg)

- **Small variants:** Normalize calls and assess inheritance with VBT, bcftools mendelian2, or RTG mendelian.
- **Structural variants:** Harmonize sequence-resolved insertions and deletions with Truvari phab, merge with SURVIVOR or Jasmine, and assess inheritance in the merged calls.

## Usage

Install Nextflow 25.10 or later and Docker. For small variants, [build the evaluator image](docker/xy-tools/README.md) first. Run from the repository root:

```bash
nextflow run main.nf -profile docker \
  --fasta reference.fa --mother mother.vcf.gz --father father.vcf.gz \
  --child child.vcf.gz --outdir results
```

See the [usage guide](docs/usage.md) for samplesheets, tool selection, and sex chromosome analysis.

## Pipeline output

Open `results/summary.tsv` for per-method counts and consistency rates. See the [output guide](docs/output.md) for annotated calls, exclusions, and metric definitions.

## Citations

See [CITATIONS.md](CITATIONS.md) for software references.
