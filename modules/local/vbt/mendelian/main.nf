process VBT_MENDEL {
    label 'process_medium'

    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(vcfs), path(indices)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path('native/*trio.vcf'), emit: result
    tuple val(meta), path('native'),                             emit: native_files
    tuple val(meta), path('task_versions.yml'),                  emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-mother', '-father', '-child', '-ref', '-outDir', '-filter', '-no-call', '-thread-count'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in vbt_args; use the pipeline parameter instead'
    meta = meta + [tool: 'vbt']

    """
    mkdir native
    /home/varbenchtools/vbt mendelian ${args} \\
        -mother mother.vcf.gz \\
        -father father.vcf.gz \\
        -child child.vcf.gz \\
        -ref ${fasta} \\
        -outDir native \\
        -filter none \\
        -no-call explicit \\
        -thread-count ${task.cpus}
    detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: vbt
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    meta = meta + [tool: 'vbt']

    """
    mkdir native
    cp ${projectDir}/tests/data/modules/sm/vbt.trio.vcf native/stub.trio.vcf
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
