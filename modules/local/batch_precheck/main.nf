process BATCH_PRECHECK {
    label 'process_single'
    cpus 1
    memory 1.GB

    input:
    val checks
    path inputs, stageAs: 'inputs/input????/*', arity: '1..*'
    val csvGate

    output:
    path 'precheck.ok', emit: ready

    script:
    if (checks.size() != inputs.size()) error 'Batch precheck input count mismatch'
    def manifest = groovy.json.JsonOutput.toJson(checks.withIndex().collect { check, i ->
        check + [staged: inputs[i].toString()]
    })
    """
    cat > checks.json <<'END_CHECKS'
${manifest}
END_CHECKS
    python3 - <<'PYTHON'
import json
from pathlib import Path
import pysam

for check in json.loads(Path('checks.json').read_text(encoding='utf-8')):
    with pysam.VariantFile(check['staged']) as vcf:
        if len(vcf.header.samples) != 1:
            raise ValueError(f"Row {check['row']}, {check['role']}: Each --{check['role']} input and CSV role must contain exactly one sample; split multi-sample VCFs before running: {check['source']}")
Path('precheck.ok').touch()
PYTHON
    """

    stub:
    """
    touch precheck.ok
    """
}
