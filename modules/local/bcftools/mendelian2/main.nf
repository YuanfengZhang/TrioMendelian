process BCF_MENDEL {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcf), path(tbi), path(ped)

    path parBeds, stageAs: 'xy_resources/*'

    output:
    tuple val(meta), path('bcftools.vcf.gz'), emit: result
    tuple val(meta), path('native.txt'),                        emit: native_files
    tuple val(meta), path('task_versions.yml'),                 emit: versions

    script:
    def policyArgs = "--child-sex ${meta.child_sex}" +
        (parBeds ? ' --par-dir xy_resources' : '') +
        (meta.ypar_masked ? ' --ypar-masked' : '')
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '--child-sex', '--par-dir', '--ypar-masked',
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
            '--child-sex', '--par-dir', '--ypar-masked',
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
    bcftools +mendelian2 ${args} ${vcf} -Oz -o bcftools.vcf.gz -P ${ped} ${policyArgs} -m a ${args_plugin}
    bcftools +mendelian2 ${args} ${vcf} -P ${ped} ${policyArgs} -m c ${args_plugin} > native.txt
    detected=\$(bcftools --version | sed -n '1s/.* //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: bcftools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    revision=unavailable
    [ ! -f /opt/triomendelian/revisions/bcftools ] || revision=\$(cat /opt/triomendelian/revisions/bcftools)
    printf '  source_revision: "%s"\\n  xy_policy_version: "xy-native-v1"\\n' "\$revision" >> task_versions.yml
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
