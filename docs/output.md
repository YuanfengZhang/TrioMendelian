# TrioAnalysis: Output

In direct mode, paths below are relative to CLI `--outdir` (default `results`), the complete analysis result root. In CSV mode, the analysis layout is rooted independently at each row's `outdir`; only Nextflow execution reports use CLI `--outdir`.

## Pipeline overview

```
results/
├── pipeline_info/
│   ├── run_parameters.json
│   ├── versions.yml
│   ├── trace.tsv
│   ├── report.html
│   └── timeline.html
├── preprocess/
├── sm/
│   ├── merged/
│   ├── vbt/
│   ├── bcftools/
│   └── rtgtools/
├── sv/
│   ├── preprocess/
│   ├── survivor/
│   └── jasmine/
├── summary.tsv
└── summary.md
```

## Run parameters and versions

`pipeline_info/` holds execution records.

- `run_parameters.json`: every parameter with its effective value, including resolved aliases, tool selection, child sex and XY BED paths. BED SHA256 hashes are recorded in the per-tool metrics when XY evaluation is active.
- `versions.yml`: versions detected in executed tasks, keyed by fully qualified process name, with the runtime image reference. Unavailable probes are marked `unavailable`; unselected analysis tools have no task entries. `scripts/record_versions.sh` writes image IDs and RepoDigests under `.work/provenance/`; that file records what actually ran, which `versions.yml` alone does not.
- `trace.tsv`, `report.html`, `timeline.html`: Nextflow execution resource reports.

## Preprocessing

`preprocess/` holds intermediate files and the sample name mapping. In SV mode, `sv/preprocess/` keeps the joint Truvari phab output. Records phab could not resolve (symbolic alleles, BNDs, sizes outside the configured range) go to `*.unsupported.vcf.gz` files with per-reason counts. These records are excluded from merging, and the pipeline does not claim phab processed them.

`sm/merged/` holds the merged trio VCF produced for bcftools and RTG mendelian runs.

## SM results

For each requested tool, `sm/<tool>/` contains:

- `trio.annotated.vcf.gz` and `trio.annotated.vcf.gz.tbi`: the trio records with `MC_STATUS`, `MC_REASON`, and `MC_TOOL` annotations. Samples are read by sample name, and native tools may reorder them.
- `metrics.tsv` and `metrics.json`: counts and rates per tool. JSON includes chromosome strata and XY region strata when applicable; TSV contains scalar summary fields.
- `native/`: raw tool output. VCF files, logs, or counts as each tool emits them.

## SV results

For each requested merger, `sv/<merger>/python/` contains `trio.annotated.vcf.gz`, its index, and `metrics.tsv`/`metrics.json`. `sv/<merger>/native/` holds the merger's own output. The basic SV evaluator runs on the merger's cluster alleles, so the annotation reflects merged records rather than the original per-sample ALT sequences.

## Summary files

- `summary.tsv`: one row per tool or merger with total, evaluable, consistent, violation, not-evaluable, and unsupported counts, evaluable fraction, and consistency rate. Detailed strata and XY provenance stay in each tool's `metrics.json`.
- `summary.md`: the same numbers as a readable report.

## Annotations

The evaluator adds three INFO fields to annotated VCFs:

| Field | Meaning |
|---|---|
| `MC_STATUS` | `consistent`, `violation`, `not_evaluable`, or `unsupported` |
| `MC_REASON` | Skip or failure reason, such as `missing_required_GT`, `xy_uncovered`, or `xy_ploidy_mismatch` |
| `MC_TOOL` | Tool or merger that produced the record |

Missing calls stay missing. The pipeline does not run `bcftools merge --missing-to-ref`, so absent genotypes are never rewritten as reference calls. Look at the evaluable fraction together with the consistency rate; variant-only VCFs often share fewer evaluable records across the trio.

## Metrics

The consistency rate is `consistent / (consistent + violation)`. A zero denominator is reported as `NA` or `null`. `metrics.json` carries an `xy_evaluation` block when the adapter records XY context with the child sex, whether XY evaluation was enabled, the BED file names and SHA256 hashes, and the interval strategy used. `strata` adds XY region breakdowns when that evaluation runs.

## CSV result roots and batch reports

Each CSV row's `outdir` is the complete result root for that trio × type, including preprocessing, tool results, summaries, and provenance. Relative row paths resolve against the CSV's parent directory. CLI `--outdir` in CSV mode only controls the batch `pipeline_info/trace.tsv`, `pipeline_info/report.html`, and `pipeline_info/timeline.html`; it neither prefixes nor overrides row destinations. Relative CLI paths resolve against the launch directory (`launchDir`). Omitting CLI `--outdir` uses `results/pipeline_info/` for these reports. Task tags identify the analysis ID and type; reports are not duplicated into row directories.

For example, with `samples.csv` in the launch directory, row destinations `analyses/a-sm` and `analyses/b-sv`, and no CLI `--outdir`:

```text
results/pipeline_info/
├── trace.tsv
├── report.html
└── timeline.html
analyses/
├── a-sm/                 # Complete first trio × type result root
│   ├── preprocess/
│   ├── sm/
│   ├── summary.tsv
│   ├── summary.md
│   └── pipeline_info/   # run_parameters.json and versions.yml
└── b-sv/                 # Complete second trio × type result root
    ├── preprocess/
    ├── sv/
    ├── summary.tsv
    ├── summary.md
    └── pipeline_info/   # run_parameters.json and versions.yml
```

The minimal repository-example command is shown in [batch usage](usage.md#multiple-trios-in-one-session).
