#!/usr/bin/env bash
# Generate small module inputs from the repository's synthetic trio fixtures.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .local/module-fixtures/tmp
export TMPDIR="$PWD/.local/module-fixtures/tmp"
for mode in sm sv; do
    args=()
    if [[ "$mode" == sv ]]; then
        args+=(
            --mother "$PWD/tests/data/mother.sv.vcf"
            --father "$PWD/tests/data/father.sv.vcf"
            --child "$PWD/tests/data/child.sv.vcf"
        )
    fi
    scripts/run_nextflow.sh run main.nf -profile test,docker --type "$mode" \
        --outdir "$PWD/.local/module-fixtures/$mode" \
        -work-dir "$PWD/.local/module-fixtures/work-$mode" "${args[@]}"
done
PYTHON="${PYTHON:-python}"
"$PYTHON" - <<'PY'
from pathlib import Path
import shutil

root = Path.cwd()
destination = root / 'tests/data/modules'
destination.mkdir(parents=True, exist_ok=True)
for mode in ('sm', 'sv'):
    source = root / '.local/module-fixtures' / mode
    target = destination / mode
    target.mkdir(exist_ok=True)
    for path in (source / 'preprocess').glob('*.vcf.gz*'):
        if '.input.' not in path.name and '.pre.' not in path.name:
            shutil.copy2(path, target / path.name)
    if mode == 'sm':
        for path in (source / 'sm/merged').glob('*vcf.gz*'):
            shutil.copy2(path, target / path.name)
        for path in (source / 'sm/bcftools/native').glob('bcftools.vcf.gz'):
            shutil.copy2(path, target / path.name)
        shutil.copy2(source / 'sm/bcftools/metrics.json', target / 'metrics.json')
        shutil.copy2(source / 'sm/bcftools/trio.annotated.vcf.gz', target / 'annotated.vcf.gz')
        shutil.copy2(source / 'sm/bcftools/trio.annotated.vcf.gz.tbi', target / 'annotated.vcf.gz.tbi')
        shutil.copy2(source / 'sm/rtgtools/native/rtgtools.vcf.gz', target / 'rtgtools.vcf.gz')
        vbt = next((source / 'sm/vbt/native').rglob('*trio.vcf'))
        shutil.copy2(vbt, target / 'vbt.trio.vcf')
    else:
        for path in (source / 'sv/preprocess').glob('*'):
            if path.is_file() and (path.name.endswith(('.vcf', '.vcf.gz', '.tbi', '.bed'))):
                shutil.copy2(path, target / path.name)
shutil.copy2(root / 'tests/data/reference.fa', destination / 'reference.fa')
(destination / 'task_versions.yml').write_text('"fixture":\n  tool: bcftools\n  version: "1.24"\n  container: "synthetic-test-input"\n')
PY
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD/tests/data/modules:/data" -w /data \
    --entrypoint /bin/bash ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha \
    -c 'samtools faidx reference.fa'
printf 'trio\tmother\t0\t0\t2\t0\ntrio\tfather\t0\t0\t1\t0\ntrio\tchild\tfather\tmother\t2\t0\n' > tests/data/modules/trio.ped
