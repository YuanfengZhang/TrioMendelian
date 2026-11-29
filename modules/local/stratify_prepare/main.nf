process STRATIFY_PREPARE {
    cache 'deep'
    input:
    path manifest, stageAs: 'manifest.tsv'
    path beds, stageAs: 'bed???????'
    path builder, stageAs: 'prepare.py'
    output:
    path 'intervals.tsv', emit: index
    script:
    """
    python3 prepare.py manifest.tsv intervals.tsv bed???????
    """
}
