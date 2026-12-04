# TrioMendelian

TrioMendelian checks whether a child's whole-genome variant calls are compatible with inheritance from the mother and father. Give it three single-sample VCFs and the reference FASTA used to call them. It reports which calls each method could assess, which violated its inheritance rules, and why other calls were left out.

![Workflow map showing the small-variant and structural-variant branches](docs/images/triomendelian_metro_map_animated.svg)

## Analysis routes

| Input | How the trio is compared |
| --- | --- |
| Small variants (`sm`) | Normalize calls against the reference. VBT compares haplotypes; bcftools mendelian2 and RTG mendelian assess merged trio records. |
| Structural variants (`sv`) | Harmonize sequence-resolved insertions and deletions with Truvari phab. Cluster the harmonized calls with SURVIVOR, Jasmine, or both, then assess inheritance separately for each merger. |

## Try the pipeline

Install Nextflow 25.10 or later and Docker, then [build the runtime image](docker/triomendelian/README.md). Run the bundled small-variant trio from the repository root:

```bash
nextflow run main.nf -profile test,docker --outdir results/test-sm
```

Open `results/test-sm/summary.tsv` for one row per evaluator.

To use local linux/amd64 SIF files instead of Docker, keep the filenames listed in `conf/singularity.config` and select the `singularity` profile:

```bash
nextflow run main.nf -profile test,singularity --singularity-image-dir /path/to/images --outdir results/test-sif
```

The project authors cannot provide prebuilt Singularity images. Build the SIF files from the Docker images listed in `conf/containers.config`. To use the `singularity` profile, pass `--singularity-image-dir /path/to/images` or set `params.singularityImageDir` in `conf/singularity.config` to your image directory.

- [Usage](docs/usage.md): run your own trio or a samplesheet, select tools, and configure sex chromosomes or BED strata.
- [Output](docs/output.md): locate annotated calls, check exclusions, and interpret the denominators.
- [Citations](CITATIONS.md): cite Nextflow and the software used for your analysis.

## Pipeline parameters

Supply `--fasta` and choose **one** input mode. For one trio, pass `--mother`, `--father` and `--child`. For a batch, pass `--input` instead; each row specifies its own analysis type, child sex and output directory. The [usage guide](docs/usage.md) includes runnable examples for both modes.

### Required inputs

| Parameter | Type | Required for | Value |
| --- | --- | --- | --- |
| `--fasta` | String (path) | Both modes | Reference FASTA used to call the variants; shared by all batch rows. |
| `--mother` | String (path) | One trio | Mother's single-sample VCF or bgzip-compressed VCF. |
| `--father` | String (path) | One trio | Father's single-sample VCF or bgzip-compressed VCF. |
| `--child` | String (path) | One trio | Child's single-sample VCF or bgzip-compressed VCF. |
| `--input` | String (path) | Batch | CSV with columns `child,mother,father,child_gender,type,outdir`. Relative row paths resolve against the CSV directory. Do not combine with direct VCF inputs or explicit `--type`, `--child-sex` or `--gender`. |

### Analysis and output

| Parameter | Type | Default | What it controls |
| --- | --- | --- | --- |
| `--type` | Single choice | `sm` | Single-trio analysis route: `sm` or `sv`. Does not separate a mixed VCF. |
| `--sm-tools` | Multiple choice (comma-separated) | `vbt,bcftools,rtgtools` | Comma-separated subset of small-variant evaluators. |
| `--sv-merge` | Multiple choice (comma-separated) | `survivor,jasmine` | Comma-separated subset of SV mergers. Each yields a separate assessment. |
| `--regions-bed` | String (path) | No restriction | Keep normalized records whose reference span, including any padding base, overlaps a target in a `.bed` or `.bed.gz` file. |
| `--stratification` | String (path) | Off | Report MCR by BED region using a stratification TSV or a reusable `regions.parquet` index. Unlike `--regions-bed`, this groups results rather than restricting the input. |
| `--miss-as-ref` | Boolean | `false` | For eligible diploid events, score exactly one missing parental GT as `0/0` for transmission only. Results use separate assumed-reference states. |
| `--outdir` | String (path) | `results` | Single trio: analysis output directory. Batch: run reports and shared stratification index; each row's `outdir` controls its analysis outputs. A relative CLI path resolves against the launch directory. |
| `--help` | Boolean | `false` | Print command-line help and exit without analysing inputs. |

### Sex chromosomes

| Parameter | Type | Default | What it controls |
| --- | --- | --- | --- |
| `--child-sex` | Single choice | `unknown` | `female`, `male` or `unknown` for a single trio. Known sex and matching region definitions are needed to assess X/Y. In batch mode use the `child_gender` column. |
| `--gender` | Single choice | Unset | Alias for `--child-sex`. Conflicting explicit values are rejected. |
| `--par-dir` | String (path) | Unset | Directory containing the four assembly-matched X/Y PAR and nonPAR BED files. See [sex chromosome analysis](docs/usage.md#sex-chromosome-analysis) for filenames. |
| `--ypar-masked` | Boolean | `false` | Set `true` only for calls made with Y-PAR masking and diploid X-PAR calling. Requires `--par-dir`. |

### Structural variants

| Parameter | Type | Default | What it controls |
| --- | --- | --- | --- |
| `--sv-min-size` | Integer | `50` bp | Minimum absolute REF/ALT length difference before PHAB, inclusive. |
| `--sv-max-size` | Integer | `50000` bp | Maximum absolute REF/ALT length difference before PHAB, inclusive. |
| `--sv-distance` | Integer | `1000` bp | Maximum distance used for clustering SV calls. |
| `--phab-align` | Single choice | `mafft` | PHAB alignment backend: `mafft`, `poa` or `wfa`. |

### Resources and Nextflow options

| Parameter | Type | Default | What it controls |
| --- | --- | --- | --- |
| `--max-cpus` | Integer | `14` | Local executor CPU budget and upper bound per task; minimum 1. |
| `--max-memory` | String (memory size) | `64 GB` | Local executor memory budget and upper bound per task. RTG and Jasmine require at least `2 GB`. Quote values containing a space. |

Nextflow's own options use a single dash: `-profile docker` runs with containers, `-profile local` uses host tools, and `-profile test,docker` supplies bundled example inputs. Use `-resume` to reuse completed tasks, `-w DIR` to choose the work directory, `-c FILE` for an additional Nextflow configuration, or `-params-file FILE` to load pipeline parameters from YAML or JSON.

### Extra tool arguments

All options below are optional strings and default to an empty string. Pass each as one quoted value. The workflow rejects overrides of managed settings such as input/output paths, sample order and thread counts.

| Parameter | Type | Command or step receiving the arguments |
| --- | --- | --- |
| `--samtools-faidx-args` | String | `samtools faidx` reference indexing |
| `--bcftools-view-args` | String | `bcftools view` during input preparation; use `'-t chr1:10000-20000'` to select an interval by input POS before normalization. |
| `--prepare-view-args` | String | Compatibility alias for `--bcftools-view-args`. |
| `--prepare-norm-args` | String | `bcftools norm` during input preparation |
| `--prepare-sort-args` | String | `bcftools sort` during input preparation |
| `--bcftools-reheader-args` | String | `bcftools reheader` for sample renaming |
| `--bcftools-merge-args` | String | `bcftools merge` for the SM trio |
| `--split-norm-args` | String | `bcftools norm` when splitting PHAB output |
| `--annotate-sort-args` | String | Sorting records for annotation |
| `--rtg-format-args` | String | `rtg format` reference preparation |
| `--rtg-mendelian-args` | String | `rtg mendelian` evaluation |
| `--vbt-args` | String | VBT trio analysis |
| `--jasmine-args` | String | Jasmine SV merging |
| `--phab-args` | String | Truvari PHAB harmonization; select the backend with `--phab-align` |
| `--bcftools-mendelian-args` | String | Extra options for the `bcftools +mendelian2` invocation |
| `--bcftools-mendelian-plugin-args` | String | Extra `mendelian2` plugin options; its parser does not use a `--` separator |

## MC_STATUS annotations

| `MC_STATUS` | Meaning |
| --- | --- |
| `consistent` | Compatible with Mendelian inheritance |
| `violation` | Incompatible with Mendelian inheritance |
| `not_evaluable` | Insufficient information to score; see `MC_REASON` |
| `unsupported` | Record type or context not supported by the method |
| `consistent_assumed_ref` | Compatible assuming one missing parental genotype is `0/0` |
| `violation_assumed_ref` | Incompatible assuming one missing parental genotype is `0/0` |

## TODO

- [ ] Accept a gVCF alongside each trio member's VCF. When a VCF genotype is partial or missing, or the site has no VCF record, use that member's gVCF to distinguish evidence for a reference call from insufficient evidence to assign a genotype.
- [ ] Add a gVCF-only mode to evaluate Mendelian consistency from one gVCF per trio member, without requiring separate variant VCFs.

For both planned modes, users should quality-control each gVCF before running the analysis.
