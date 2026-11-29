process STRATIFY_COUNT {
    tag { "${meta.label}:${meta.tool}" }
    cpus { params.stratification_workers as int }
    input:
    tuple val(meta), path(vcf), path(tbi), path(child, stageAs: 'child.xy.vcf')
    path index, stageAs: 'intervals.tsv'
    output:
    tuple val(meta), path('stratification.tsv'), emit: table
    script:
    def xy = child ? '--child-xy child.xy.vcf' : ''
    def workers = Math.min(task.cpus as int, params.stratification_workers as int)
    """
    stratify-count --index intervals.tsv --vcf ${vcf} ${xy} --workers ${workers} --output stratification.tsv
    """
}
