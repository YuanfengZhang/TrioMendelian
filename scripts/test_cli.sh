#!/usr/bin/env bash
# Validate the kebab-case CLI that users type.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .work/cli-tests
if scripts/run_nextflow.sh run main.nf -profile test,docker \
    --sm-tools vbt --sm-tools bcftools \
    --outdir .work/cli-tests/conflict -ansi-log false \
    > .work/cli-tests/conflict.log 2>&1; then
    echo 'Expected duplicate option to fail' >&2
    exit 1
fi
/usr/bin/rg -q 'Duplicate option --sm-tools' .work/cli-tests/conflict.log
scripts/run_nextflow.sh run main.nf -profile test,docker \
    --sm-tools bcftools --child-sex female \
    --outdir .work/cli-tests/single-final -ansi-log false \
    > .work/cli-tests/single-final.log 2>&1
[ -f .work/cli-tests/single-final/sm/bcftools/trio.annotated.vcf.gz ]
[ ! -d .work/cli-tests/single-final/sm/vbt ]
[ ! -d .work/cli-tests/single-final/sm/rtgtools ]
/usr/bin/rg -q '"effective_child_sex":"female"' .work/cli-tests/single-final/pipeline_info/run_parameters.json
scripts/run_nextflow.sh run main.nf -profile test,docker --type sv \
    --mother tests/data/mother.sv.vcf --father tests/data/father.sv.vcf \
    --child tests/data/child.sv.vcf --sv-merge=survivor --child-sex=female \
    --outdir .work/cli-tests/sv-final -ansi-log false > .work/cli-tests/sv-final.log 2>&1
[ -f .work/cli-tests/sv-final/sv/survivor/python/metrics.json ]
[ ! -d .work/cli-tests/sv-final/sv/jasmine ]
/usr/bin/rg -q '"effective_child_sex":"female"' .work/cli-tests/sv-final/pipeline_info/run_parameters.json
echo 'CLI alias checks passed (SM, SV, sex and conflict).'
