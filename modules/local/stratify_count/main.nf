process STRATIFY_COUNT {
    tag { "${meta.label}:${meta.tool}" }

    input:
    tuple val(meta), path(vcf), path(tbi), path(child, stageAs: 'child.xy.vcf')
    path index, stageAs: 'bed-index/*'

    output:
    tuple val(meta), path('stratification.tsv'), emit: table

    script:
    def xy = !child ? '' : (meta.miss_as_ref ? '--child-scored child.xy.vcf' : '--child-xy child.xy.vcf')
    def workers = task.cpus as int
    """
    set -o pipefail
    bash "${projectDir}/bin/stratify-index" unpack bed-index/* |
        stratify-count \\
            --index /dev/stdin \\
            --vcf ${vcf} ${xy} \\
            --workers ${workers} \\
            --output stratification.tsv
    """
}
