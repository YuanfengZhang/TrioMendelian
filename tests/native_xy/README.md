# Native XY validation

These portable synthetic tests exercise tool-native interfaces separately from Nextflow and Python adapter tests. Run from the repository root with Python 3.10 or newer. Assembly checks additionally require pysam and explicit reference paths. Reference FASTAs must be supplied separately.

Use new absolute output paths for each run, for example under `.local/validation/`.

```bash
W="$PWD/.local/validation/native"
python -B tests/native_xy/generate_extra.py --output "${W}-extra"
python -B tests/native_xy/run_native.py --adapter adapter.json --work-dir "${W}-bc"
python -B tests/native_xy/check_fragment_boundaries.py --adapter adapter.json --output "${W}-boundaries"
python -B tests/native_xy/check_priorities.py --adapter adapter.json --output "${W}-priorities"
python -B tests/native_xy/check_bcftools.py --adapter adapter.json --invalid-fixtures "${W}-extra/cli" --output "${W}-bc-extra"
```

A bcftools adapter JSON has this shape; replace the executable with its actual path and set `BCFTOOLS_PLUGINS` when needed:

```json
{"tool":"bcftools","argv":["/absolute/bcftools","+mendelian2","{trio}","-p","child,father,mother","--child-sex","{sex}","--par-dir","{par_dir}","{masked_flag}","-m","a","-o","{work}/result.vcf"],"output":"{work}/result.vcf"}
```

RTG uses `check_rtg.py --jar JAR --output OUTPUT`, with optional `--java` wrapper. VBT uses `check_vbt.py --binary BINARY --events EXTRA --output OUTPUT`, `check_vbt_extra.py`, and `check_vbt_resources.py`; resource checks require `--boundaries`, `--priorities`, and `--invalid-fixtures`. Legacy differential checks require `--baseline`; `--x-par` selects the separate X-PAR mode. Each runner's `--help` gives its required inputs. Container wrappers should use the fixed local image ID, `--network none`, and same-path repository mounts.

## Fixtures and scope

`oracle_cases.py` defines 36 site-model cases. `run_native.fixture` generates synthetic X/Y A1100 reference sequences, three role VCFs, a trio VCF, pedigree, and four BED files. `event_cases.py` adds 15 replay, phase, overlap, and multiallelic cases. Other runners generate boundary, priority, malformed-resource, missing/record-free, and nonempty complex autosome/X-PAR differential cases.

`check_mixed_core.cpp` tests six core-helper cases and requires the production core implementation. The tests do not establish whole-genome performance or equal record/event counts across algorithms.
