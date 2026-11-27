process BCF_MENDEL {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcf), path(tbi), path(ped)

    output:
    tuple val(meta), path('bcftools.vcf.gz'), emit: result
    tuple val(meta), path('native.txt'),                        emit: native_files
    tuple val(meta), path('task_versions.yml'),                 emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-o', '--output', '-O', '--output-type', '--threads', '-P', '--ped', '-p', '--pfm', '--rules',
            '--rules-file', '-m', '--mode', '--'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in bcftools_mendelian_args; use the pipeline parameter instead'
    def args_plugin = task.ext.args_plugin ?: ''
    if (args_plugin.toString().split(/[\s'"]+/).any { token ->
        [
            '-P', '--ped', '-p', '--pfm', '--rules', '--rules-file', '-m', '--mode', '--'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in bcftools_mendelian_plugin_args; use the pipeline parameter instead'
    // mendelian2 implements run(), so its own parser rejects the generic plugin -- separator.
    meta = meta + [tool: 'bcftools']

    """
    bcftools +mendelian2 ${args} ${vcf} -Oz -o bcftools.vcf.gz -P ${ped} --rules GRCh38 -m a ${args_plugin}
    bcftools +mendelian2 ${args} ${vcf} -P ${ped} --rules GRCh38 -m c ${args_plugin} > native.txt
    detected=\$(bcftools --version | sed -n '1s/.* //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: bcftools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    meta = meta + [tool: 'bcftools']

    """
    cp ${projectDir}/tests/data/modules/sm/bcftools.vcf.gz bcftools.vcf.gz
    echo stub > native.txt
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
