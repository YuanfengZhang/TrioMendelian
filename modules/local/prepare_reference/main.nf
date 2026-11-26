process PREPARE_REFERENCE {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag "${fasta}"

    input:
    path fasta, stageAs: 'input_reference.fa'

    output:
    tuple path('reference.fa'), path('reference.fa.fai'), emit: reference
    path 'task_versions.yml',                             emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-o', '--output', '-r', '--region-file', '-n', '--length', '-i', '--reverse-complement', '-f',
            '--fastq', '--fai-idx', '--gzi-idx', '-@', '--threads'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in samtools_faidx_args; use the pipeline parameter instead'

    """
    cp -L ${fasta} reference.fa
    samtools faidx ${args} reference.fa
    detected=\$(samtools --version | sed -n '1s/.* //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: samtools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/reference.fa reference.fa
    cp ${projectDir}/tests/data/modules/reference.fa.fai reference.fa.fai
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
