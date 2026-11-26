# Architecture and testing

## Ownership and layout

`main.nf` validates parameters and constructs input channels. `workflows/trioanalysis.nf` connects the analysis subworkflows and final provenance collection.

| Package | Responsibility |
|---|---|
| `subworkflows/local/prepare_trio` | Copy/index the reference, select samples, normalize SM inputs and rename roles |
| `subworkflows/local/sm_mendelian` | Independent VBT, bcftools and RTG routes |
| `subworkflows/local/sv_harmonize_merge` | SV filtering, chunked PHAB, splitting and independent mergers |
| `subworkflows/local/evaluate_trio` | Native-output adaptation, common evaluation and summary |
| `modules/local/<operation>` | One executable process, metadata, applicable environment and colocated tests |
| `tests/local` | Python scientific and structural contract tests |
| `tests/*.nf.test` | Pipeline selection, validation and end-to-end acceptance |

`local` describes source ownership. Calling a standard tool does not make a module an upstream nf-core component. This pipeline's modules contain trio-specific staging, adaptation, safety checks or output contracts and remain local.

The neighboring rnaseq checkout's `samtools/faidx` package pins samtools/htslib 1.25 and reports versions using an `eval` output. TrioAnalysis retains its accepted samtools 1.24 runtime and the private reference copy before indexing. The package has not been imported as an upstream replacement. `modules.json` therefore has an empty `repos` map. No unused `modules/nf-core` or `subworkflows/nf-core` directories are created. Future upstream imports must retain their license and record their actual revision; modified local implementations must not claim upstream provenance.

## Channel contracts

Sample inputs use `[meta, vcf, selected_sample]`, with `meta = [id: role, role: role]`. Prepared sample outputs use `[meta, vcf, index]`. Roles are exactly `mother`, `father`, and `child`.

`PREPARE_TRIO` assembles trio VCFs and indexes in explicit mother/father/child order after all three tasks finish. Task completion order never determines family membership. The reference is a reusable value channel containing `[fasta, fai]`.

Native analysis results use `[meta, native_vcf]`, with `meta = [id: 'trio', tool: tool_name]`. Annotated outputs use `[meta, annotated_vcf, index]`; metrics use `[meta, metrics_json]`. Subworkflows expose named outputs, including internal version-file channels. See each `meta.yml` for the full interface.

VBT receives separate VCFs and the reference. bcftools and RTG receive the merged VCF and pedigree; RTG additionally receives its own reference SDF. All selected branches can run independently. SV mergers similarly consume separate split VCFs without depending on each other.

## Environments and containers

Docker remains the acceptance backend. `conf/containers.config` pins the existing accepted images; package `environment.yml` files document pinned dependencies for tools with a known package equivalent. These files do not establish a tested Conda execution profile.

VBT and the selected source-built Jasmine image are container-only packages because an equivalent Conda build has not been verified. The software-free pedigree task needs no environment file. Provenance aggregation uses a pinned Python environment and a standard-library helper. Tasks inherit the pipeline's configured container unless a tool-specific selector overrides it.

Resource labels, retries and task scratch settings remain in `conf/base.config`. `conf/modules.config` controls publication and suppresses internal `task_versions.yml` files. The final `RUN_INFO` task aggregates these files into `pipeline_info/versions.yml`, retaining process-qualified keys and runtime image references. Repeated sample and annotation tasks add role or tool suffixes to their keys. `bin/collect_versions.py` sorts keys, deduplicates identical records and rejects conflicting records. A tool that cannot report a version is marked `unavailable`. Image tags are not image digests.

PHAB chunks preserve native strict-overlap components under the actual buffer, with at most 100 indivisible components per invocation. Duplicate BED rows remain present. CPU allocation affects threads only, so resource sweeps use fixed scientific boundaries.

Helpers stay in `bin/`. Processes include helper content digests in their task scripts, so changing evaluation or PHAB helper logic invalidates the relevant resume cache.

## Test inputs

`tests/data/` contains synthetic, fixed-seed trios. `tests/data/modules/` contains prepared inputs for isolated tests; regenerate them with:

```bash
scripts/prepare_module_test_data.sh
python scripts/make_edge_fixtures.py
```

The regeneration script runs real tools into `.work/module-fixtures/` and replaces only the prepared fixture files. Review fixture changes before regenerating snapshots. It does not access real analysis datasets or pull images.

RTG Mendelian module tests build their SDF in an nf-test setup task rather than storing a version-dependent binary index in the repository.

## Running tests

```bash
# Scientific rules and source/package contracts
python -m unittest discover -s tests/local -v

# Real-container component tests
scripts/run_nf_test.sh --tag modules,subworkflows

# Pipeline integration tests
scripts/run_nf_test.sh --tag pipeline
```

`nf-test.config` searches the project root to discover colocated tests. Pipeline tests load `conf/test.config` explicitly; module/subworkflow tests supply their own inputs. All use task-local output directories. Set `NFT_WORKDIR` to a project-local directory to isolate test outputs. Run suites serially: nf-test 0.9.3 walks project directories before filtering dependencies, so another live container task can expose a permission-restricted scratch directory even with separate work directories.

The local wrapper supports the existing nf-test 0.9.3 installation: its launcher uses Java 17, Nextflow uses `NXF_JAVA_HOME`, and `NXF_SYNTAX_PARSER=v1` handles the spread calls generated by this nf-test version. Direct `nf-test test` on newer Nextflow installations needs equivalent settings. No minimum-version validation is implied by testing on a newer installed runtime.

## Snapshot review

Create or update snapshots only after successful runs whose output changes are understood:

```bash
scripts/run_nf_test.sh modules/local/prepare_reference/tests/main.nf.test --update-snapshot
scripts/run_nf_test.sh modules/local/prepare_reference/tests/main.nf.test
```

`tests/lib/TrioSnapshot.groovy` projects output onto named channels, filenames, decompressed VCF records, sample columns and deterministic metrics. Execution-dependent VCF metadata, absolute task paths, log timing and compressed/index checksums are excluded. Tuple positions remain significant. Summary rows are sorted by tool name so asynchronous task completion cannot change report order. Runtime versions are checked separately from biological content.

Real-container tests validate the actual tools. Stub runs check wiring and declared outputs only; they do not establish scientific correctness. Never accept a snapshot update solely to make a failing test pass.

## Keyed multi-trio execution

Direct CLI inputs and CSV rows normalize to the same immutable analysis metadata. One graph gates all analyses on whole-sheet and VCF-header preflight, prepares the shared reference once, groups exactly three role-specific VCF/index pairs per analysis, and branches SM/SV by row type. Every analysis-scoped output retains metadata; native tool outputs add a tool name without replacing analysis identity. Independent queues use strict keyed joins, while evaluation combines each analysis's original with its multiple tool results. Metrics are grouped by the expected tool set per analysis; versions and summaries never collect across analyses. RTG reference formatting is shared once. Publication and mode-dependent memory selectors read task metadata, not the global default type.
