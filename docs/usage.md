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

Small variant analysis is the default. For structural variant VCFs, use the same command with `--type sv`. Use `--regions-bed targets.bed` (or `.bed.gz`) to select normalized records after hap.py preprocessing for SM or after PHAB for SV. BED coordinates are zero-based, half-open; contig names must match the VCF. A record is kept when its reference span, including the anchor base, overlaps any interval. All three family members use the same targets. For a single interval, `--bcftools-view-args '-t chr1:10000-20000'` selects by original VCF position before normalization. If both options are supplied, both filters apply. `--stratification` groups results for reporting without filtering the analysis.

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

**Prepare separate SM and SV inputs.** If a family member’s VCF contains both small variants (SM) and structural variants (SV), we recommend separating them before running TrioMendelian. Use the three SM VCFs for the `sm` run and the three SV VCFs for the `sv` run. Selecting a mode does not sort records between workflows.

- In `sm` mode, each sample passes through hap.py `pre.py --leftshift --decompose --keep-hom-ref`, followed by `bcftools norm -m -any` to split multiallelic records before VBT, bcftools, and RTG. The workflow has no size or symbolic-ALT filter to select small variants for you.
- In `sv` mode, bcftools splits multiallelic records before size filtering. A record passes to PHAB only if it has one ALT, both REF and ALT contain only A/C/G/T/N (case-insensitive), and the absolute difference between their lengths falls within the configured inclusive bounds. Other records go to the unsupported VCFs.

The hap.py `v0.3.16-beta` container retains explicit reference genotypes at the resulting primitive sites and preserves phased allele order. Missing records are not filled as reference calls. Inspect `preprocess/*.pre.vcf.gz` for GT and PS: bcftools and RTG can mark adjacent sites as individually consistent even when the phased child haplotypes cannot be inherited.

- **Small variants:** `--sm-tools` accepts a comma-separated subset of `vbt,bcftools,rtgtools`; all three run by default. VBT assesses haplotypes, while bcftools and RTG assess record-level inheritance. Interpret rates within each method.
- **Structural variants:** `--sv-merge` accepts `survivor`, `jasmine`, or both (default). Truvari phab harmonizes sequence-resolved insertions and deletions from `--sv-min-size` to `--sv-max-size` (defaults: 50 and 50000 bp). These size limits apply only before phab. Harmonized records are passed to the mergers without a second size cutoff. Symbolic input alleles and breakends are excluded. `--phab-align` selects `mafft` (default), `poa`, or `wfa`. The aligner can change allele representation; `--sv-distance` (default: 1000 bp) controls how closely events must lie to be considered for merging.
- **Tool-specific options:** Pass additional flags as one quoted value, for example `--phab-args '--buffer 50'`. To keep a value containing spaces together, quote it inside the option string. Options are passed as literal arguments: shell variables, command substitutions, and wildcards are not expanded. Unbalanced quotes and multiline values are rejected. Changing the buffer changes harmonization regions. See the [parameter schema](../nextflow_schema.json) for available options.

### Allow one missing parental genotype (`--miss-as-ref`)

Add `--miss-as-ref` to the run command to score an event when **exactly one parent** has a fully missing genotype (`./.` or `.|.`) or no corresponding input record. The option is off by default and applies to both SM (bcftools, RTG, VBT) and SV (Jasmine, SURVIVOR). All three input VCFs are still required. For example, if the mother and child are both `0/1` and the father has no record, transmission is consistent *assuming* the father is `0/0`. The assumption is used only for scoring: it does not establish coverage, change a GT, override the native tool decision, or add an event the tool did not report.

The child and the other parent must both have complete, traceable genotypes. A missing child, two missing parents, or a partial genotype such as `0/.` is not eligible. The rule applies only to autosomes and confirmed diploid PAR events. Filtered records, ambiguous allele or cluster matches, and events crossing a PAR boundary do not qualify. A verified parental `0/0` or `0|0` is scored as observed, not assumed.

In the scored VCF, `MC_STATUS` is `consistent_assumed_ref` or `violation_assumed_ref`. `MC_ASSUMED_PARENT` identifies the parent (`mother` or `father`); `MC_ASSUMED_SOURCE` distinguishes a fully missing input genotype (`no_call`) from an absent input record (`no_record`). The measured consistency rate is C/(C+V), using only observed consistent (C) and violating (V) events. The combined rate is (C+A)/(C+V+A+B), adding assumed consistent (A) and assumed violating (B) events. A zero denominator gives an unavailable rate.

### Scalability of three Truvari phab backends

WFA was fastest and MAFFT used the least memory on the public HG002/HG003/HG004 trio. Each backend ran once with Truvari 5.4.0 on [the same GRCh38 pbsv inputs](https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/PacBio_HiFi-Revio_20231031/pacbio-wgs-wdl_germline_20231031/) and regions, with two logical CPUs and a 64 GiB memory limit. The host CPU frequency was 3384 MHz; memory was configured at 3200 MT/s (1600 MHz DDR clock).
| `--phab-align` | PHAB elapsed time | Peak RSS |
|---|---:|---:|
| `wfa` | 7 min 28 s | 23.67 GiB |
| `poa` | 8 min 39 s | 45.05 GiB |
| `mafft` (default) | 1 h 4 min 16 s | 3.62 GiB |

## Sex chromosome analysis

Set `--child-sex male` or `--child-sex female` (`child_gender` in the samplesheet) and supply `--par-dir` with assembly-matched BED files for X-PAR, X-nonPAR, Y-PAR, and Y-nonPAR. Without a known child sex or region definitions, X/Y calls are not evaluable. Use `unknown` (the default) when child sex is unavailable. The directory must contain one file ending in each of `chrX_PAR.bed`, `chrX_nonPAR.bed`, `chrY_PAR.bed`, and `chrY_nonPAR.bed`; `.bed.gz` is also accepted.

Set `--ypar-masked true` only if calls were made with Y-PAR masking and diploid X-PAR calling. This declaration enables X-PAR evaluation; it does not mask the reference. Y-PAR is always excluded. Without the declaration, eligible nonPAR calls can still be evaluated. In batch mode the declaration applies to every row.

## MCR by BED regions

Pass `--stratification strata.tsv` to add one region report per selected tool and trio. Omit this option to skip index preparation and counting. For the stratification file format, see the [hap.py documentation](https://github.com/YuanfengZhang/hap.py/blob/master/doc/happy.md#stratification-via-bed-regions).

The pipeline first merges intervals from all input BED files by region label into a single Parquet index, then queries the index to calculate MCR for each region label. It writes the LZ4-compressed index to `<command-line outdir>/stratification/regions.parquet`. To reuse it with the same regions and reference assembly, pass `--stratification /path/to/regions.parquet` instead of the TSV.
