# Testing

Run these commands from the repository root. For container-backed small variant tests, [build the evaluator image](containers.md) first.

## Unit and component tests

```bash
python -m unittest discover -s tests/local -v
scripts/run_nf_test.sh
```

Unit tests cover input and module interfaces, missing genotypes, XY regions, exclusion reasons, metric accounting and deterministic summaries. Component tests cover the SM tools, SV mergers and PHAB. See [native XY tests](../tests/native_xy/README.md) for standalone tool tests.

## Pipeline smoke tests

```bash
scripts/run_nextflow.sh run main.nf -profile test,docker --outdir results/test-sm
scripts/run_nextflow.sh run main.nf -profile test,docker --type sv \
  --mother tests/data/mother.sv.vcf \
  --father tests/data/father.sv.vcf \
  --child tests/data/child.sv.vcf \
  --outdir results/test-sv
```

The `test` profile uses a short synthetic reference. Supply reference-compatible VCFs, FASTA and assembly-specific XY BEDs for other datasets. Synthetic tests cover known cases; they do not measure whole-genome performance or clinical accuracy. Stub runs do not test tool algorithms.
