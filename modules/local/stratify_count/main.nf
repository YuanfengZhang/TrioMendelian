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
    stratify-count \\
        --index "${index}" \\
        --vcf ${vcf} ${xy} \\
        --workers ${workers} \\
        --output stratification.tsv
    """
}
