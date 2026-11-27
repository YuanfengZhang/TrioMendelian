process SURVIVOR_MERGE {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(mother), path(father), path(child)

    output:
    tuple val(meta), path('survivor.vcf'), emit: result
    tuple val(meta), path('task_versions.yml'),              emit: versions

    script:
    if (task.ext.args) error 'SURVIVOR merge accepts positional parameters, not ext.args; use sv_distance and sv_min_size'
    meta = meta + [tool: 'survivor']

    """
    printf '%s\\n' '${mother}' '${father}' '${child}' > list.txt
    SURVIVOR merge list.txt ${(params.svDistance != null ? params.svDistance : params.sv_distance)} 1 1 0 0 ${(params.svMinSize != null ? params.svMinSize : params.sv_min_size)} survivor.vcf
    detected=\$(SURVIVOR 2>&1 | sed -n 's/.*Version: \\([^ ]*\\).*/\\1/p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: survivor
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    meta = meta + [tool: 'survivor']

    """
    cp ${projectDir}/tests/data/modules/sv/jasmine.empty.vcf survivor.vcf
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
