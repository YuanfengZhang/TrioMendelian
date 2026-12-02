process SV_PREPARE {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcfs), path(indices)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path('mother.supported.vcf.gz'), path('father.supported.vcf.gz'), path('child.supported.vcf.gz'), path('*.supported.vcf.gz.tbi'), path('phab.bed'), emit: supported
    tuple val(meta), path('*.unsupported.vcf.gz*'),    emit: unsupported
    tuple val(meta), path('unsupported.metrics.json'), emit: metrics
    tuple val(meta), path('task_versions.yml'),        emit: versions

    script:
    def helperHash = (file("${projectDir}/bin/trio_utils.py").text).hashCode()

    """
    # helper-content: ${helperHash}
    for role in mother father child; do
        bcftools norm --no-version -m -any -Oz -o "\${role}.split.vcf.gz" "\${role}.vcf.gz"
    done
    python3 ${projectDir}/bin/trio_utils.py sv-prepare \\
        --inputs mother.split.vcf.gz father.split.vcf.gz child.split.vcf.gz \\
        --reference ${fasta} \\
        --min-size ${(params.svMinSize != null ? params.svMinSize : params.sv_min_size)} \\
        --max-size ${(params.svMaxSize != null ? params.svMaxSize : params.sv_max_size)}
    detected=\$(python3 -c 'import pysam; print(pysam.__version__)' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: pysam
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/sv/*.supported.vcf.gz* .
    cp ${projectDir}/tests/data/modules/sv/*.unsupported.vcf.gz* .
    cp ${projectDir}/tests/data/modules/sv/phab.bed phab.bed
    echo '{}' > unsupported.metrics.json
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
