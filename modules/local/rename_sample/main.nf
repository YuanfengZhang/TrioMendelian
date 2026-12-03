process RENAME_SAMPLE {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcf, stageAs: 'source.vcf.gz'), path(tbi, stageAs: 'source.vcf.gz.tbi')

    output:
    tuple val(meta), path("${meta.role}.vcf.gz"), path("${meta.role}.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path('task_versions.yml'),                                                      emit: versions

    script:
    def args = ToolArgs.render('bcftools_reheader_args', task.ext.args)
    def role = meta.role

    """
    bcftools query -l ${vcf} > original.txt
    echo '${role}' > names.txt
    bcftools reheader ${args} -s names.txt ${vcf} -o ${role}.vcf.gz
    bcftools index -t ${role}.vcf.gz
    detected=\$(bcftools --version | sed -n '1s/.* //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}:${meta.role}":
  tool: bcftools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz ${meta.role}.vcf.gz
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz.tbi ${meta.role}.vcf.gz.tbi
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}:${meta.role}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
