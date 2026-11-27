process MAKE_PED {
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    val meta

    output:
    tuple val(meta), path('trio.ped'),          emit: pedigree
    tuple val(meta), path('task_versions.yml'), emit: versions

    script:
    def childSex = meta.child_sex
    def sex = childSex == 'female' ? 2 : (childSex == 'male' ? 1 : 0)

    """
    printf 'trio\\tmother\\t0\\t0\\t2\\t0\\ntrio\\tfather\\t0\\t0\\t1\\t0\\ntrio\\tchild\\tfather\\tmother\\t${sex}\\t0\\n' > trio.ped
    detected='${workflow.manifest.version}'
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: pipeline
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/trio.ped trio.ped
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
