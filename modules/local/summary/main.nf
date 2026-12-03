process SUMMARY {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(metrics, stageAs: 'metrics??/*')

    output:
    tuple val(meta), path('summary.tsv'),       emit: table
    tuple val(meta), path('summary.details.json'), emit: details
    tuple val(meta), path('task_versions.yml'), emit: versions

    script:
    def helperHash = (file("${projectDir}/bin/summarize.py").text).hashCode()

    """
    # helper-content: ${helperHash}
    python3 ${projectDir}/bin/summarize.py
    detected=\$(python3 -c 'import platform; print(platform.python_version())' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: python
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    printf 'tool\\ttotal\\nfixture\\t5\\n' > summary.tsv
    echo '{}' > summary.details.json
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
