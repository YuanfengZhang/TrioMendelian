# TrioAnalysis: Usage

The parameter schema in `nextflow_schema.json` is the source of truth for parameter names, types, and defaults. The tables below repeat it for reading convenience.

## Getting started

TrioAnalysis requires Nextflow 25.10 or later and Docker. Docker is enabled by default; add `-profile local` to run without containers.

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

## PHAB alignment and chunking

MAFFT is the default for Truvari phab. Select a backend with `--phab-align mafft|poa|wfa`. Backend changes can alter variant representation; an overall accuracy improvement has not been demonstrated.

PHAB partitions BED rows using the actual buffer and native strict-overlap components, with at most 100 indivisible components per invocation. Original duplicate rows are retained. CPU allocation controls worker threads and does not change boundaries.

## Extra tool arguments

The 16 public extra-argument parameters use kebab-case names, for example `--phab-args`. They are optional strings with an empty default. Quote the whole option string so Nextflow receives one value. Use the installed tool version's supported options. A help listing alone does not establish that an option works in the selected image.

| Pipeline parameter | Command receiving options | Process extension |
|---|---|---|
| `--samtools-faidx-args` | `PREPARE_REFERENCE`: samtools faidx | `task.ext.args` |
| `--prepare-view-args` | `PREPARE_SAMPLE`: bcftools view -s | `task.ext.args` |
| `--prepare-norm-args` | `PREPARE_SAMPLE`: bcftools norm -c | `task.ext.args_norm` |
| `--prepare-sort-args` | `PREPARE_SAMPLE`: bcftools sort -T | `task.ext.args_sort` |
| `--bcftools-norm-args` | `NORMALIZE_SM`: bcftools norm -m | `task.ext.args` |
| `--bcftools-reheader-args` | `RENAME_SAMPLE`: bcftools reheader -s | `task.ext.args` |
| `--bcftools-merge-args` | `MERGE_SM`: bcftools merge mother | `task.ext.args` |
| `--split-norm-args` | `SPLIT_SV`: bcftools norm -m | `task.ext.args` |
| `--annotate-sort-args` | `ANNOTATE`: bcftools sort | `task.ext.args` |
| `--rtg-format-args` | `RTG_FORMAT`: rtg format -o | `task.ext.args` |
| `--rtg-mendelian-args` | `RTG_MENDEL`: rtg mendelian -i | `task.ext.args` |
| `--vbt-args` | `VBT_MENDEL`: /home/varbenchtools/vbt mendelian | `task.ext.args` |
| `--jasmine-args` | `JASMINE_MERGE`: jasmine file_list= | `task.ext.args` |
| `--phab-args` | `PHAB`: truvari phab | `task.ext.args` |
| `--bcftools-mendelian-args` | `BCF_MENDEL`: bcftools +mendelian2 | `task.ext.args` |
| `--bcftools-mendelian-plugin-args` | `BCF_MENDEL`: mendelian2 custom run() parser (no -- separator) | `task.ext.args_plugin` |

For example, this PHAB option combination was exercised in real-container module tests:

```bash
nextflow run main.nf -profile docker --type sv \
  --mother mother.sv.vcf.gz --father father.sv.vcf.gz --child child.sv.vcf.gz \
  --fasta reference.fa --sv-merge survivor,jasmine \
  --phab-align mafft --phab-args '--buffer 50 --debug' --outdir results/sv
```

The input paths are placeholders. Changing the buffer changes native harmonization regions and chunk boundaries; it is a scientific parameter, not a resource-only tuning option. `--buffer 50` and `--buffer=50` are supported; duplicate buffer options and abbreviated forms are rejected.

A custom Nextflow configuration can set the same process extension. Save this as `tool-options.config` and supply `-c tool-options.config` to the run command:

```groovy
process {
    withName: PHAB {
        ext.args = '--buffer 25 --debug'
    }
}
```

This selector pattern and option combination were also tested with the real PHAB container. Choose the public CLI parameter or the selector configuration for a given slot to avoid competing assignments. For `PREPARE_SAMPLE`, use `ext.args_norm` for normalization and `ext.args_sort` for sorting; `ext.args` applies only to sample selection. For `BCF_MENDEL`, use `ext.args_plugin` for the plugin slot.

### Managed options and parser limits

The modules reject finite lists of options that would override managed inputs, outputs, sample selection or trio order, thread limits, backend selection, and scientific missing-genotype rules. Use modeled pipeline parameters for these settings. In particular:

- PHAB reserves `--align`, `--threads`, `--region`, `--reference`, `--output`, `--maxsize`, `--samples`, and `--mafft-params`, including managed short forms. Choose alignment with `--phab-align`; nested MAFFT parameters remain managed.
- bcftools merge reserves `--missing-to-ref`; RTG reserves `--lenient`; Jasmine reserves `--default-zero-genotype` and genotype-suppression options. These settings would change missing-genotype handling.
- Jasmine reserves `threads` and managed input/output/merge-distance keys, including optional leading dashes. Extra arguments cannot bypass its single-thread safety setting.
- The checks are not a general shell parser or a security sandbox. Supply trusted option strings; no claim is made that every conflicting spelling or arbitrary shell construct is detected.

`mendelian2` uses a custom native `run()` parser. Both `bcftools_mendelian_args` and `bcftools_mendelian_plugin_args` reach that parser; do not insert the generic bcftools plugin `--` separator. The real-container interface test exercised `--bcftools-mendelian-args '--targets chr1'` and `--bcftools-mendelian-plugin-args '--verbosity 3'`. Options advertised by native help, including `--regions-overlap` and `--no-version`, were not accepted by this plugin; do not use them as examples.

SURVIVOR `merge` has positional arguments, so there is no `survivor_args` option or arbitrary flags slot. `--sv-distance` controls its distance position and `--sv-min-size` controls minimum size. Minimum support remains 1, same-type matching 1, strand matching 0, and size matching 0; input lists, sample order, and output paths are managed. Bundled Python helpers, pedigree creation, index commands, sample discovery, reference-contig whitelisting, and version probes have no public extra-argument slots.

## Input requirements

Each input VCF or VCF.gz must be readable and must use the same reference coordinate system as the FASTA given with `--fasta`. A reference mismatch fails immediately; the pipeline does not switch references or rewrite REF alleles.

Every input VCF must contain exactly one sample. Split multi-sample VCFs before running; sample-selector parameters are no longer supported. Input files are never modified.

## Parameter names

Public CLI and params-file keys use kebab-case. Groovy configuration files may use internal underscore identifiers. Underscore CLI spellings and repeated CLI options are rejected. Sample-selector parameters have been removed.

## Pipeline parameters

### Direct trio inputs

| Parameter | Type | Description |
|---|---|---|
| `--mother` | string | Path to the mother VCF or VCF.gz file. |
| `--father` | string | Path to the father VCF or VCF.gz file. |
| `--child` | string | Path to the child VCF or VCF.gz file. |
| `--fasta` | string | Shared reference genome FASTA, required in both input modes. |
| `--input` | string | Six-column batch CSV; replaces the three direct VCF paths and row-specific type/sex options. |

### Mode and tools

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--type` | string | `sm` | `sm` for small variants, `sv` for structural variants. |
| `--sm-tools` | string | `vbt,bcftools,rtgtools` | Comma-separated SM tools: any subset of `vbt`, `bcftools`, `rtgtools`. |
| `--sv-merge` | string | `survivor,jasmine` | Comma-separated SV mergers: any subset of `survivor`, `jasmine`. |

### SV evaluation

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--sv-min-size` | integer | `50` | Minimum SV size in bp for records sent to SV mergers. |
| `--sv-max-size` | integer | `50000` | Maximum SV size in bp for records sent to SV mergers. |
| `--sv-distance` | integer | `1000` | Maximum merge distance in bp for SV merging. |
| `--phab-align` | string | `mafft` | Truvari phab backend: `mafft`, `poa`, or `wfa`. |

### Sex chromosome evaluation

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--child-sex` | string | `unknown` | Sex of the child: `female`, `male`, or `unknown`. Feeds the SM pedigree and the XY evaluation adapters in both modes. |
| `--gender` | string | none | Alias for `--child-sex`. Takes precedence over config defaults; setting both with conflicting values fails. |
| `--par-dir` | string | none | Directory with four GIAB XY BED files: `chrX_PAR`, `chrX_nonPAR`, `chrY_PAR`, `chrY_nonPAR`, each optionally `.gz` compressed. All four must be present for XY evaluation to run; otherwise the pipeline warns and skips XY. |

### Other

| Parameter | Type | Default | Description |
|---|---|---|---|
| `--regions` | string | none | Restrict analysis to a bcftools target expression such as `chr1:10000-20000`. This is not a BED path. |
| `--outdir` | string | `results` | Direct mode: complete analysis result root. CSV mode: batch Nextflow report root only; does not prefix or override row destinations. Relative to the launch directory. |
| `--max-cpus` | integer | `14` | Maximum CPU allocation for one executor. |
| `--max-memory` | string | `55410065408 B` | Maximum memory allocation for one executor. |
| `--help` | boolean | `false` | Print the usage message and exit. |

## Profiles

| Profile | Effect |
|---|---|
| `docker` | Runs tasks in the versioned containers from `conf/containers.config`. Enabled by default. |
| `local` | Runs tasks on the host, without containers. |
| `test` | Points the four required inputs at the small synthetic dataset in `tests/data/`. |

## Test data

`tests/data/` holds a small synthetic dataset generated with a fixed seed. Rebuild it with `scripts/make_fixtures.py`. Run the pipeline against it with:

```bash
nextflow run main.nf -profile test,docker --outdir .work/test-sm
```

Container-backed test suites are described in `docs/validation.md`.

## Multiple trios in one session

Use `--input samples.csv --fasta reference.fa` to run multiple independent analyses in one Nextflow session. The CSV must contain exactly these six unique columns (column order may vary):

```csv
child,mother,father,child_gender,type,outdir
inputs/a.child.vcf.gz,inputs/a.mother.vcf.gz,inputs/a.father.vcf.gz,male,sm,results/a-sm
inputs/b.child.vcf.gz,inputs/b.mother.vcf.gz,inputs/b.father.vcf.gz,female,sv,results/b-sv
```

Each row runs one `sm` or `sv` analysis. To run both modes, provide two rows with different output directories. `child_gender` accepts `male`, `female`, or `unknown`. The column spelling `child_gender` is intentional; public command-line options use hyphens. Every VCF must contain exactly one sample, in CSV and direct-input modes. No sample-selector options are supported.

Relative VCF paths and row output directories are resolved against the CSV's parent directory, not the launch directory. Absolute paths remain absolute. UTF-8 BOM, CRLF, spaces, quoted commas and escaped quotes follow CSV quoting rules. Unknown, duplicate or missing columns, malformed rows and empty fields are errors. Index files need not exist before preprocessing.

`--input` cannot be combined with direct `--mother`, `--father`, or `--child` paths, sample selectors, or explicit `--type`, `--child-sex`, or `--gender` overrides. Type and sex keys in a params file also conflict. Do not use the single-trio `test` profile for CSV runs; it populates direct inputs. Shared `--fasta`, `--par-dir`, tool selections, regions and scientific/tool options apply to all rows. All inputs must use the shared reference coordinate system. Incomplete XY BED sets retain the existing warning-and-disabled behavior.

Each CSV row's `outdir` is the complete result root for that trio × type, including preprocessing, tool results, summaries, and `pipeline_info/run_parameters.json` and `versions.yml`. CLI `--outdir` in CSV mode only selects where the batch Nextflow reports are written: `<outdir>/pipeline_info/trace.tsv`, `<outdir>/pipeline_info/report.html`, and `<outdir>/pipeline_info/timeline.html`. It is not a prefix for row paths and never overrides row `outdir` values. It can be omitted: the default is `results/pipeline_info/`. Relative CLI `--outdir` paths resolve against the launch directory (`launchDir`), while relative CSV paths resolve against the CSV's parent directory. In direct mode, CLI `--outdir` remains the complete analysis result root.

The CLI report root may be an ancestor of row directories only when its reserved `pipeline_info` directory is disjoint from them; the global and row roots themselves cannot be identical. Row directories cannot be identical, nested, or symlink aliases. Source, work and input-file locations are protected. Existing output directories are allowed for reruns and `-resume`; existing results are never deleted.

The entire sheet and all input sample headers pass preflight before any analysis task starts. Nextflow may still initialize its own logs, cache and session-report directories before validation fails. This is not a cross-session lock: never run independent sessions that publish to the same destinations. One executor CPU/memory budget is shared by the complete batch; adding rows does not multiply available resources.

A portable example is available in `assets/samples.csv`. From the repository root:

```bash
scripts/run_nextflow.sh run main.nf --input assets/samples.csv \
  --fasta tests/data/reference.fa
```

For a small repository-fixture smoke test, run `nextflow run main.nf -c conf/test_batch.config -stub`. Remove `-stub` to execute the tools in containers. This batch configuration does not set direct trio paths.

`unknown` preserves unknown-sex pedigree and XY-disabled semantics. The pinned RTG mendelian tool requires a known child sex and rejects a pedigree sex code of 0; select tools that support unknown sex or provide the known sex when running RTG. The pipeline does not guess a sex to satisfy a native tool.
