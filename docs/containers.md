# Container images

`conf/containers.config` is the runtime source of truth. Pull images before running the pipeline when they are not already available locally.

## Active images

- The hap.py image provides bcftools/htslib 1.24, VBT dependencies, and the preprocessing tools.
- RTG tasks use `ghcr.io/theboutroslab/rtg-tools:3.13`.
- Jasmine tasks use `ghcr.io/sacgf/jasmine:sha-8d58486`.
- Truvari PHAB uses the pinned image recorded in `docs/images.lock.txt`; it provides Truvari 5.4.0 and MAFFT 7.526.

`docs/images.lock.txt` records active image IDs and RepoDigests inspected for this release. `pipeline_info/versions.yml` records versions detected during a run, but does not replace image provenance.

## Interface notes

- VBT output samples are mapped explicitly from `MOTHER`, `FATHER`, and `CHILD`.
- Jasmine requires `--output_genotypes`; output sample positions are mapped by role.
- PHAB output sample order is not assumed during splitting.
- PHAB uses MAFFT by default. POA and WFA remain explicit alternatives.
- Jasmine tasks keep tool threads at one.
