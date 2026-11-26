process RTG_FORMAT {
    conda "${moduleDir}/environment.yml"
    label 'process_medium'

    input:
    tuple path(fasta), path(fai)

    output:
    path 'reference.sdf',     emit: sdf
    path 'task_versions.yml', emit: versions

    script:
    if (task.memory < 2.GB) {
        error 'RTG and Jasmine require task memory of at least 2 GB (1 GB heap plus 1 GB non-heap headroom)'
    }
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            'RTG_MEM', 'RTG_JAVA', 'RTG_JAVA_OPTS', '-o', '--output', '-i', '--input', '-f', '--format',
            '--sex', '--pedigree'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in rtg_format_args; use the pipeline parameter instead'

    """
    mkdir -p .tmp
    rtg RTG_MEM=${Math.max(1, task.memory.toGiga() - 1)}g \\
        RTG_JAVA_OPTS="-Djava.io.tmpdir=\$PWD/.tmp" format ${args} \\
        -o reference.sdf ${fasta}
    detected=\$(rtg version | sed -n 's/^Product: RTG Tools \\([^ ]*\\).*/\\1/p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: rtg_tools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    mkdir reference.sdf
    echo stub > reference.sdf/README.txt
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
