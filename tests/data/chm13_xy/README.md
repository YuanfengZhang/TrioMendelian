# CHM13 XY partitions

The four compressed BEDs and `CHM13_XY_README.md` are unchanged GIAB genome stratifications v3.6 files, downloaded from:

https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/CHM13@all/XY/

`SHA256SUMS` records the original downloaded bytes. These are assembly-specific biological partitions, not high-confidence or callable regions. GIAB generated nonPAR using complementBed; the evaluator still reads all four supplied classes and never infers a missing class by complement. Do not reuse GRCh38 coordinates.

`par_regions.tsv` names canonical PAR1/PAR2 spans from these assembly-specific partitions. It does not add eligible bases to the BEDs. Coordinates are 0-based, half-open. The optional manifest uses literal tab-separated columns.

These small resource files are not reference FASTAs and do not establish that a VCF was generated against a Y-PAR-masked reference. That is a separate user declaration.
