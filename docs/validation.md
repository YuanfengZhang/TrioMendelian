# Validation

TrioAnalysis validation uses synthetic fixtures, real containers, nf-test, and Python unit tests. The release test profile uses portable synthetic inputs.

## Covered checks

- Module contract tests cover input channels, output names, sample roles, and tool-selection rules.
- Synthetic SM and SV fixtures cover VBT, bcftools mendelian2, RTG mendelian, SURVIVOR, and Jasmine.
- Evaluation tests cover missing genotypes, unsupported records, duplicate records, sex chromosome regions, PAR/nonPAR boundaries, and output metric conservation.
- Container checks verify the pinned runtime images and tool interfaces before pipeline integration tests.
- The default PHAB backend is MAFFT. PHAB region components are built independently of CPU allocation, with at most 100 indivisible components per task.

Run portable checks from the project root:

```bash
python -m unittest discover -s tests/local -v
scripts/run_nf_test.sh
```

Run the synthetic pipeline smoke tests with Docker:

```bash
scripts/run_nextflow.sh run main.nf -profile test,docker --outdir .work/test-sm
scripts/run_nextflow.sh run main.nf -profile test,docker --type sv \
  --mother tests/data/mother.sv.vcf \
  --father tests/data/father.sv.vcf \
  --child tests/data/child.sv.vcf \
  --outdir .work/test-sv
```

## Resource settings

Production CPU and memory settings are defined in `conf/modules.config`; executor limits are defined in `conf/base.config` and `nextflow.config`.

## Scope limitations

Synthetic tests validate interfaces and known answers. Full-trio validation requires user-supplied reference-compatible VCF and FASTA files. Container image IDs and digests are recorded in `docs/images.lock.txt`; `pipeline_info/versions.yml` records versions observed during a run but does not replace image provenance.
