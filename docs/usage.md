# TrioMendelian: Usage

## Inputs

**Reference genome (required):** Pass the reference FASTA used to call the input VCFs via `--fasta`. Both SM and SV analyses require it. In batch mode, all rows share this reference; run different assemblies separately. Only the bundled test profiles supply a reference by default. The pipeline generates the FASTA index (`.fai`) automatically.

Provide one single-sample VCF per family member, uncompressed or bgzip-compressed. Input VCF indexes are optional. Contigs absent from the FASTA are dropped; a mismatched REF allele stops the run. An absent genotype is not evidence for a reference call.

**Check family roles before running.** For each trio, verify against your sample records that the mother, father, and child VCFs belong to three distinct individuals and that each is assigned to the correct role. The pipeline checks that each VCF contains one sample, but it does not reject the same VCF in two roles. Such a run can finish with misleading Mendelian consistency results.

## Running one trio

From the repository root, use Nextflow 25.10 or later with Docker. [Build the TrioMendelian runtime image](../docker/triomendelian/README.md) before running either analysis mode.

```bash
nextflow run main.nf -profile docker \
  --mother inputs/mother.vcf.gz --father inputs/father.vcf.gz \
  --child inputs/child.vcf.gz --fasta reference.fa --outdir results/family-a
```

Small variant analysis is the default. For structural variant VCFs, use the same command with `--type sv`. To restrict the analysis to an interval, use `--regions chr1:10000-20000` with a contig name from your reference.

## Samplesheet input

Use `--input` to run multiple analyses with one reference. Supply all six columns, with one row per trio and analysis type:

```csv
child,mother,father,child_gender,type,outdir
inputs/a.child.vcf.gz,inputs/a.mother.vcf.gz,inputs/a.father.vcf.gz,female,sm,analyses/a-sm
inputs/b.child.vcf.gz,inputs/b.mother.vcf.gz,inputs/b.father.vcf.gz,male,sv,analyses/b-sv
```

```bash
nextflow run main.nf -profile docker --input samples.csv --fasta reference.fa --outdir reports
```

VCF paths and result directories in the CSV are relative to the samplesheet. Give each row a distinct, non-nested result directory. In batch mode, `--outdir` selects the directory for Nextflow execution reports and any index built from a stratification manifest; it is relative to the launch directory and does not prefix row paths. Do not combine a samplesheet with direct trio inputs, `--type`, `--child-sex`, or the single-trio `test` profile. Tool selections and reference settings apply across rows. A runnable [example samplesheet](../assets/samples.csv) uses `tests/data/reference.fa`.

To try both routes with bundled data, run:

```bash
nextflow run main.nf -profile docker --input assets/samples.csv \
  --fasta tests/data/reference.fa --outdir reports/example
```

Read `results/example-sm/summary.tsv` and `results/example-sv/summary.tsv` for the two analyses.

## Analysis options

**Choosing a branch.** For a single trio, the default is `--type sm`. You may specify it explicitly, but no flag is needed to disable the SV branch. Use `--type sv` to run SV analysis instead. With `--input`, each samplesheet row must set `type` to `sm` or `sv`; do not set a global `--type`. To run only SM analyses in a batch, use `sm` on every row.

**Using a mixed VCF.** A VCF can contain both small and structural variants. Its contents do not trigger a second branch. Selecting `sm` chooses the workflow, not a record filter. SM preprocessing runs hap.py `pre.py --leftshift --decompose --keep-hom-ref` on each family member, then splits multiallelic output with `bcftools norm -m -any` before VBT, bcftools, and RTG, but does not remove records based on size or symbolic ALT. If you want small-variant-only results, filter each input VCF to the intended alleles before running SM analysis. In `sv` mode, bcftools splits multiallelic input before size filtering. Only records with one ALT, sequence-resolved REF and ALT (A/C/G/T/N, case-insensitive), and an absolute allele-length difference within the configured inclusive bounds are passed to phab. Other records go to the unsupported VCFs.

The hap.py `v0.3.16-beta` container retains explicit reference genotypes at the resulting primitive sites and preserves phased allele order. Missing records are not filled as reference calls. Inspect `preprocess/*.pre.vcf.gz` for GT and PS: bcftools and RTG can mark adjacent sites as individually consistent even when the phased child haplotypes cannot be inherited.

- **Small variants:** `--sm-tools` accepts a comma-separated subset of `vbt,bcftools,rtgtools`; all three run by default. VBT assesses haplotypes, while bcftools and RTG assess record-level inheritance. Interpret rates within each method.
- **Structural variants:** `--sv-merge` accepts `survivor`, `jasmine`, or both (default). Truvari phab harmonizes sequence-resolved insertions and deletions from `--sv-min-size` to `--sv-max-size` (defaults: 50 and 50000 bp). These size limits apply only before phab. Harmonized records are passed to the mergers without a second size cutoff. Symbolic input alleles and breakends are excluded. `--phab-align` selects `mafft` (default), `poa`, or `wfa`. The aligner can change allele representation; `--sv-distance` (default: 1000 bp) controls how closely events must lie to be considered for merging.
- **Tool-specific options:** Pass additional flags as one quoted value, for example `--phab-args '--buffer 50'`. Changing the buffer changes harmonization regions. See the [parameter schema](../nextflow_schema.json) for available options.

### Scalability of three Truvari phab backends

WFA was fastest and MAFFT used the least memory on the public HG002/HG003/HG004 trio. Each backend ran once with Truvari 5.4.0 on the same GRCh38 pbsv inputs and regions, with two logical CPUs and a 64 GiB memory limit. The host CPU frequency was 3384 MHz; memory was configured at 3200 MT/s (1600 MHz DDR clock).
| `--phab-align` | PHAB elapsed time | Peak RSS |
|---|---:|---:|
| `wfa` | 7 min 28 s | 23.67 GiB |
| `poa` | 8 min 39 s | 45.05 GiB |
| `mafft` (default) | 1 h 4 min 16 s | 3.62 GiB |

## Sex chromosome analysis

Set `--child-sex male` or `--child-sex female` (`child_gender` in the samplesheet) and supply `--par-dir` with assembly-matched BED files for X-PAR, X-nonPAR, Y-PAR, and Y-nonPAR. Without a known child sex or region definitions, X/Y calls are not evaluable. Use `unknown` (the default) when child sex is unavailable. The directory must contain one file ending in each of `chrX_PAR.bed`, `chrX_nonPAR.bed`, `chrY_PAR.bed`, and `chrY_nonPAR.bed`; `.bed.gz` is also accepted.

Set `--ypar-masked true` only if calls were made with Y-PAR masking and diploid X-PAR calling. This declaration enables X-PAR evaluation; it does not mask the reference. Y-PAR is always excluded. Without the declaration, eligible nonPAR calls can still be evaluated. In batch mode the declaration applies to every row.

## Count variants by BED region

Pass `--stratification strata.tsv` to add one region report per selected tool and trio. Omit this option to skip index preparation and counting.

The manifest is UTF-8 text with no header: one unique, nonempty label, a literal tab, and a plain or gzip-compressed BED path per line. Relative paths resolve against the manifest directory, not the launch directory. Absolute paths are also accepted. For example:

```text
coding	beds/coding.bed.gz
benchmark	beds/benchmark.bed
```

BED coordinates are zero-based, half-open; contig names must match the VCF exactly. BEDs can be unsorted, have extra columns or contain no intervals. Blank lines and `#` comments in BEDs are ignored. Intervals must have a nonnegative start and an end greater than the start. The pipeline validates and merges intervals separately for each label before analysis starts. With `-resume`, changes to BED contents invalidate preparation even if file size and timestamp are unchanged.

The shared LZ4 index is written to `<command-line outdir>/stratification/regions.parquet`. On a later run with the same strata and assembly, pass this file to `--stratification` instead of the TSV; no BED preparation is needed.

## Resources and checks

`--max-cpus` and `--max-memory` cap process resources. RTG and Jasmine require a memory cap of at least 2 GB. The `STRATIFY_PREPARE` and `STRATIFY_COUNT` processes request eight CPUs by default; adjust their `cpus` directives in a Nextflow configuration if needed. Use `-resume` with the same work directory to reuse completed tasks.

Run `nf-test test modules/local/make_ped/tests/main.nf.test --profile local` for the same container-free pedigree test as CI. Use nf-test 0.9.5, Nextflow 26.10.7 and `NXF_SYNTAX_PARSER=v1`. For the complete suite, [build and load the local runtime image](../docker/triomendelian/README.md), make the external PHAB, SURVIVOR and Jasmine images from `conf/containers.config` available to Docker, and run `nf-test test` from the project root. The default test profile is Docker. A stub checks wiring, not the algorithms.

See the [output guide](output.md) to interpret the result for each tool.

## Run nf-test cases in parallel

From the project root, activate the normal nf-test 0.9.5 / Nextflow environment and pre-cache the required runtime and container images. The POSIX scheduler uses Python 3.11+ (standard library); nf-test still owns discovery, assertions, snapshots and JUnit. The project must ignore `/.local/` and track nothing under it.

```sh
python3 tests/run_nf_tests.py --dry-run                 # list IDs, singleton shards and names
python3 tests/run_nf_tests.py --case ID                 # replace ID with a listed key; repeat to select more
python3 tests/run_nf_tests.py --retry RUN/results.json  # retry failed or interrupted cases only
python3 tests/run_nf_tests.py --jobs 60                 # full suite; opt in only on a suitably sized host
```

The default is one worker. `--jobs N` (1–60) limits simultaneous cases, not total workflow CPUs or memory. The scheduler limits JVM processor discovery and common numerical thread pools; containers and pipeline tasks still need their declared resources. Wait for other suite runs to finish before requesting 60 workers.

Each invocation prints its directory under `.local/validation/`. `manifest.json` records discovery; `results.json` is replaced after each case. Each case gets a private project copy, launch directory, temporary files, work, framework log and `results.xml`. Use `tail -F RUN/ID/console.log` for live output. The scheduler checks each singleton shard with a native dry run before execution and always passes `--ci`. Ctrl-C terminates its active process groups; pending cases remain retryable. Exit codes: 0 success, 1 failure, 130 interrupted. Remove completed run directories when no longer needed.
