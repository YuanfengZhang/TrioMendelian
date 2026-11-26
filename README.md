# TrioAnalysis

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.10.0-0DC09D.svg?labelColor=000000&logo=nextflow&logoColor=white)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com/)

## Introduction

TrioAnalysis is a Nextflow DSL2 pipeline for Mendelian consistency analysis of whole-genome variant calls. It takes VCF files from a mother-father-child trio and a reference FASTA as input, and produces annotated VCFs and per-tool consistency reports. Small variant analysis (`--type sm`) uses VBT, bcftools mendelian2, or RTG mendelian. Structural variant analysis (`--type sv`) uses Truvari phab to harmonize calls before merging with SURVIVOR or Jasmine.

![TrioAnalysis metro map](docs/images/trioanalysis_metro_map_animated.svg)

## Pipeline summary

1. Reference preparation ([`PREPARE_REFERENCE`](modules/local/prepare_reference/main.nf)): stages the FASTA and indexes it with `samtools faidx`.
2. Sample preparation ([`PREPARE_SAMPLE`](modules/local/prepare_sample/main.nf)): selects the requested sample from each VCF, drops contigs absent from the reference, normalizes with `bcftools norm -c e`, sorts, and indexes. Writes the role-to-sample mapping.
3. SM normalization ([`NORMALIZE_SM`](modules/local/normalize_sm/main.nf), SM only): decompose and left-align with `bcftools norm -m -any` (replaces hap.py `pre.py`).
4. Sample renaming ([`RENAME_SAMPLE`](modules/local/rename_sample/main.nf)): reheaders sample names to their trio roles.
5. Trio merge ([`MERGE_SM`](modules/local/merge_sm/main.nf), SM): merges the three VCFs with `bcftools merge`.
6. Pedigree file ([`MAKE_PED`](modules/local/make_ped/main.nf), SM): writes `trio.ped` from the child sex.
7. Mendelian checking (SM), any combination of:
   1. [`VBT_MENDEL`](modules/local/vbt/mendelian/main.nf): haplotype-aware VBT check on the three separate VCFs.
   2. [`BCF_MENDEL`](modules/local/bcftools/mendelian2/main.nf): `bcftools +mendelian2 --rules GRCh38` on the merged VCF with the pedigree.
   3. [`RTG_MENDEL`](modules/local/rtg/mendelian/main.nf): RTG `mendelian` after `rtg format` reference preparation.
8. SV preparation ([`SV_PREPARE`](modules/local/sv_prepare/main.nf), SV): retains biallelic sequence-resolved INS/DEL records within the size range and emits the phab BED, unsupported VCFs, and per-sample exclusion counts.
9. Haplotype harmonization ([`PHAB`](modules/local/truvari/phab/main.nf), SV): Truvari `phab` over chunked BED parts.
10. Sample splitting ([`SPLIT_SV`](modules/local/split_sv/main.nf), SV): decomposes the phab output and splits it back into per-sample VCFs.
11. SV merging, any combination of:
    1. [`SURVIVOR_MERGE`](modules/local/survivor/merge/main.nf)
    2. [`JASMINE_MERGE`](modules/local/jasmine/merge/main.nf)
12. Annotation and evaluation ([`ANNOTATE`](modules/local/annotate/main.nf)): adapts native tool output, sorts, and evaluates records. Applies the basic Mendelian rules, plus sex chromosome rules when PAR BEDs are provided.
13. Summary ([`SUMMARY`](modules/local/summary/main.nf)): aggregates the per-tool metrics into `summary.tsv` and `summary.md`.
14. Run provenance aggregation ([`RUN_INFO`](modules/local/run_info/main.nf)): records effective parameters and combines version and container records from executed tasks after analysis completes.

## Usage

TrioAnalysis requires Nextflow 25.10 or later and Docker. Docker is enabled by default.

Batch mode, using the repository example:

```bash
nextflow run main.nf -profile docker \
  --input assets/samples.csv --fasta tests/data/reference.fa
```

The CSV must contain exactly six columns: `child,mother,father,child_gender,type,outdir`. Each row defines one independent `sm` or `sv` analysis. Relative VCF paths and row output directories resolve against the CSV's parent directory. `--input` cannot be combined with direct `--mother`, `--father`, or `--child` inputs or explicit `--type`, `--child-sex`, or `--gender` options.

Each CSV row's `outdir` is the complete result root for that trio × type, including provenance; use distinct, non-overlapping row directories. In CSV mode, CLI `--outdir` only chooses the batch Nextflow report root: `<outdir>/pipeline_info/{trace.tsv,report.html,timeline.html}`. It neither prefixes nor overrides row destinations. It is optional and defaults to `results`, placing reports in `results/pipeline_info/` relative to the launch directory. In direct mode, `--outdir` remains the complete analysis result root. See [batch input details](docs/usage.md#multiple-trios-in-one-session) for validation and output-directory rules.

Small variant mode:

```bash
nextflow run main.nf -profile docker \
  --mother mother.vcf --father father.vcf --child child.vcf \
  --fasta reference.fa --child-sex female --type sm \
  --sm-tools vbt,bcftools,rtgtools --outdir results/sm
```

Structural variant mode:

```bash
nextflow run main.nf -profile docker \
  --mother mother.sv.vcf --father father.sv.vcf --child child.sv.vcf \
  --fasta reference.fa --child-sex female --type sv \
  --sv-merge survivor,jasmine --outdir results/sv
```

Comma-separated options accept one or more tools. SV sizing parameters: `--sv-min-size 50 --sv-max-size 50000 --sv-distance 1000`. `--regions chr1:10000-20000` restricts analysis to an interval; it takes a bcftools target expression, not a BED path. `-resume <run name or session ID>` reuses completed tasks; do not omit the session identifier when runs run concurrently.

Each input VCF or VCF.gz must be readable and must use the same reference coordinate system as `--fasta`. A reference mismatch fails immediately. Every input VCF must contain exactly one sample. Split multi-sample VCFs before running; sample-selector parameters are no longer supported. Input files are never modified.

Parameters can also be passed with `-params-file`. The full parameter reference, including parameter names and profiles, lives in [docs/usage.md](docs/usage.md). Optional tool arguments use kebab-case parameters such as `--phab-args`; tested CLI and process-selector examples, managed-option restrictions, and the SURVIVOR positional-interface exception are described in [extra tool arguments](docs/usage.md#extra-tool-arguments).

### Local environment

```bash
scripts/run_nextflow.sh run main.nf -profile test,docker --outdir .work/test-sm
scripts/run_nextflow.sh run main.nf -profile test,docker --type sv \
  --mother tests/data/mother.sv.vcf --father tests/data/father.sv.vcf \
  --child tests/data/child.sv.vcf --outdir .work/test-sv
```

The test profile uses the portable synthetic fixtures in `tests/data/`. Set `NEXTFLOW_BIN` when Nextflow is not on `PATH`.

## Pipeline output

The results directory holds per-tool output under `sm/<tool>/` or `sv/<merger>/python/`, each with `trio.annotated.vcf.gz`, `metrics.tsv`, `metrics.json`, and a `native/` directory of raw tool output. `preprocess/` keeps intermediate files and the sample mapping. Top-level `summary.tsv` and `summary.md` combine the metrics, and `pipeline_info/` holds provenance. In direct mode it also holds execution reports; CSV mode keeps batch reports separately as described above.

Every annotated record carries `MC_STATUS`, `MC_REASON`, and `MC_TOOL` fields. See [docs/output.md](docs/output.md) for the full directory layout and metric definitions.

## Configuration

Module ownership and channel contracts are described in [the architecture and testing guide](docs/architecture.md).

`conf/base.config` holds resource labels, memory retries, concurrency, and resource caps. `conf/containers.config` pins the container images. `conf/modules.config` maps publish directories.

The production resource settings are recorded in `conf/base.config` and `conf/modules.config`. PHAB uses CPU-independent region components, so changing CPU allocation changes worker parallelism without changing chunk boundaries. Validation scope and known limitations are summarized in [validation status](docs/validation.md).

All bcftools operations, including `+mendelian2`, use the bcftools 1.24 bundled in the hap.py image, so no separate bcftools image exists. The active Jasmine image is `ghcr.io/sacgf/jasmine:sha-8d58486`, which reports Jasmine 1.2.0.

Task scratch files live in `.tmp` under the work directory.

## Testing

```bash
python -m unittest discover -s tests/local -v
scripts/run_nf_test.sh
```

`tests/data/` is a small synthetic dataset with a fixed seed; `scripts/make_fixtures.py` rebuilds it. Both modes must pass against real containers, since stubs do not count as tool validation. Test status lives in [docs/validation.md](docs/validation.md).

`scripts/run_nf_test.sh` runs nf-test with the configured Java environment. Editing an evaluation script changes its content digest, so `-resume` will not reuse old logic results.

`docs/images.lock.txt` records accepted runtime image IDs and digests. `pipeline_info/versions.yml` records versions observed during a run; unavailable probes are recorded as `unavailable`.

## Sex chromosome evaluation

To evaluate X and Y inheritance in either mode, provide the child sex and PAR/nonPAR BED files for the reference assembly:

```bash
nextflow run main.nf --type sv \
  --mother mother.vcf.gz --father father.vcf.gz --child child.vcf.gz \
  --fasta reference.fa --sv-merge jasmine --gender female \
  --par-dir /path/to/GRCh38/XY \
  --outdir results_sv_xy
```

`--gender male|female|unknown` specifies the child sex and is an alias of `--child-sex`. Conflicting values stop the run; `--gender` takes precedence over config defaults.

The `--par-dir` directory must contain one file for each of these patterns:

- `*chrX_PAR.bed[.gz]`
- `*chrX_nonPAR.bed[.gz]`
- `*chrY_PAR.bed[.gz]`
- `*chrY_nonPAR.bed[.gz]`

Use files for the input reference assembly. Coordinates are used as supplied, without conversion between assemblies or between X and Y PARs. Both `X`/`chrX` and `Y`/`chrY` contig names are accepted. A missing directory or incomplete file set produces a warning and skips XY evaluation. Duplicate matches, malformed BED files, and overlapping PAR/nonPAR intervals stop the run.

GIAB BED coordinates are 0-based, right-open. Deletions are assigned by their full reference span and insertions by their anchor site. Records crossing region boundaries or gaps are skipped; gaps excluded from the BED files remain uncovered.

| Region | Male child | Female child |
|---|---|---|
| X nonPAR | mother diploid to child haploid, father excluded | mother diploid plus father haploid to child diploid |
| Y nonPAR | father haploid to child haploid, mother excluded | unsupported, not counted as a violation |
| PAR | both parents diploid, one allele from each | same |

Evaluation assumes an XX mother, an XY father, and an XX or XY child. At haploid positions, a single allele or a homozygous pseudo-diploid genotype such as `1/1` is accepted. The latter is folded for calculation while the original GT is retained. Heterozygous pseudo-diploid calls are reported as ploidy mismatches. Complete genotypes are required only for family members involved in transmission. Sex chromosome aneuploidy and copy number changes are outside the scope of this analysis.

Skipped records receive an `unsupported` status and an `MC_REASON` of `xy_regions_unavailable` (missing resources), `child_gender_unknown`, `xy_uncovered`, `xy_boundary_or_gap`, `xy_ploidy_mismatch`, or `female_Y_nonPAR`. A missing genotype in a required family member receives `not_evaluable / missing_required_GT`.

The `xy_evaluation` block in `metrics.json` records the child sex, whether XY evaluation was enabled, the BED file names and SHA256 hashes, and the interval strategy. Results by XY region are reported under `strata`. Both modes apply these rules in the Python evaluation layer and retain the native tool annotations.

## Method limitations

### Small variants

VBT performs haplotype-aware checks; bcftools mendelian2 and RTG mendelian use record-level and pedigree rules. Their consistency rates reflect these different methods and should not be used alone to rank the tools.

VBT treats unrecorded alleles as reference. To preserve missing genotypes, the adapter recovers GTs from the original joint VCF using exact CHROM/POS/REF/ALT matches. Records without an exact match are marked not evaluable. Position alone is insufficient for recovery. Native MD annotations are retained.

### Structural variants

MAFFT is the default alignment method for Truvari phab; POA and WFA are explicit alternatives. The selected container provides Truvari 5.4.0 and MAFFT 7.526. Backend choice can change variant representation, and no overall accuracy improvement has been established.

PHAB preserves components defined by the actual buffer and Truvari's strict-overlap rule. Each invocation receives at most 100 indivisible components; changing CPU allocation changes threads, not chunk boundaries. See [validation status](docs/validation.md).

Truvari phab processes sequence-resolved INS/DEL records within the selected size range. Symbolic alleles, BNDs, and out-of-range records are written separately to `sv/preprocess/*.unsupported.vcf.gz`, with per-sample exclusion counts. The joint phab output is retained, including segments that become too short to pass the downstream size filter.

Sample splitting sends records with an ALT to the merger. Absent samples, identified by the merger's `SUPP_VEC`, are represented as `./.`. Reference-only records with no member support, including `SUPP_VEC=0`, count as missing. A generated `0/0` provides no reference evidence, and reference calls removed during splitting cannot be recovered. These outputs do not provide a complete de novo detection analysis.

SV consistency is evaluated on the merger's cluster alleles. Nearby, distinct events can fall within the same distance threshold and join one cluster. The evaluator does not realign each original ALT within that cluster, so agreement does not establish per-base haplotype or sequence equivalence. Use the native merge output when reviewing individual calls.

### Reference and inheritance assumptions

The default SV evaluation covers diploid autosomes. X/Y evaluation requires an explicit child sex and the complete PAR/nonPAR BED set described above. MT and non-standard contigs remain `unsupported`. The evaluation code is in `bin/evaluate_mendelian.py` and `bin/xy_inheritance.py`.

All inputs must use the supplied reference. A reference mismatch stops the run; reference switching and REF allele correction are not performed.

## Credits

TrioAnalysis was developed for trio Mendelian consistency analysis of WGS data. Its analysis modules and subworkflows are maintained locally, with colocated nf-test suites. No nf-core modules or subworkflows are imported.

## Citations

If you use TrioAnalysis, please cite the tools it runs. An extensive list of references is in [CITATIONS.md](CITATIONS.md).

## Batch input

See [Usage](#usage) for the batch command and [batch input and preflight rules](docs/usage.md#multiple-trios-in-one-session) for CSV validation.
