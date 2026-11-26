# GIAB GRCh38 XY fixtures

These four real BED files come from Genome in a Bottle genome stratifications **v3.3**, `GRCh38@all/XY/`. They are not synthetic fixtures.

## Source and reuse

The [v3.3 release README](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3/README.md) states: "Publicly released data are freely available for reuse without embargo." This is the upstream reuse statement; no additional SPDX license is asserted here.

- [GRCh38_chrX_PAR.bed.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3/GRCh38@all/XY/GRCh38_chrX_PAR.bed.gz)
- [GRCh38_chrX_nonPAR.bed.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3/GRCh38@all/XY/GRCh38_chrX_nonPAR.bed.gz)
- [GRCh38_chrY_PAR.bed.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3/GRCh38@all/XY/GRCh38_chrY_PAR.bed.gz)
- [GRCh38_chrY_nonPAR.bed.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3/GRCh38@all/XY/GRCh38_chrY_nonPAR.bed.gz)

## Integrity

`checksums.json` records SHA-256 for each upstream download, published fixture, and uncompressed BED content. BED bytes and intervals are unchanged. Gzip headers are regenerated with no filename and timestamp zero to omit execution metadata. Tests verify all four files and their BED content before checking real reference boundaries.
