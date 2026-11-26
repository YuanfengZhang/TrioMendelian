process BATCH_PREFLIGHT {
    label 'process_single'
    cpus 1
    memory 1.GB
    input:
    val analyses
    path inputs, stageAs: 'inputs/input????/*'
    val csvGate

    output:
    path 'preflight.ok', emit: ready

    script:
    def encoded = groovy.json.JsonOutput.toJson(analyses).bytes.encodeBase64().toString()
    """
    python3 - '${encoded}' <<'PYTHON'
import base64
import json
from pathlib import Path
import sys
import pysam

rows = json.loads(base64.b64decode(sys.argv[1]))
for row in rows:
    for role in ('mother', 'father', 'child'):
        with pysam.VariantFile(row[role]) as vcf:
            samples = list(vcf.header.samples)
        if len(samples) != 1:
            raise ValueError(f"Row {row['csv_row']}, {role}: Each --{role} input and CSV role must contain exactly one sample; split multi-sample VCFs before running: {row[role]}")
Path('preflight.ok').touch()
PYTHON
    """

    stub:
    """
    touch preflight.ok
    """
}
