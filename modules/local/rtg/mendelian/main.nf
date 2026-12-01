process RTG_MENDEL {
    conda "${moduleDir}/environment.yml"
    label 'process_medium'

    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(vcf), path(tbi), path(ped)
    path sdf

    path parBeds, stageAs: 'xy_resources/*'

    output:
    tuple val(meta), path('rtgtools.vcf.gz'), emit: result
    tuple val(meta), path('native.txt'),                        emit: native_files
    tuple val(meta), path('task_versions.yml'),                 emit: versions

    script:
    if (task.memory < 2.GB) {
        error 'RTG and Jasmine require task memory of at least 2 GB (1 GB heap plus 1 GB non-heap headroom)'
    }
    def policyArgs = "--child-sex ${meta.child_sex}" +
        (parBeds ? ' --par-dir xy_resources' : '') +
        (meta.ypar_masked ? ' --ypar-masked' : '')
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            'RTG_MEM', 'RTG_JAVA', 'RTG_JAVA_OPTS', '-i', '--input', '-o', '--output', '-t', '--template',
            '--child-sex', '--par-dir', '--ypar-masked',
            '--pedigree', '--all-records', '--remove', '--output-consistent', '--output-inconsistent', '-l',
            '--lenient', '-Z', '--no-gzip'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in rtg_mendelian_args; use the pipeline parameter instead'
    meta = meta + [tool: 'rtgtools']

    """
    mkdir -p .tmp
    RTG_MEM=${Math.max(1, task.memory.toGiga() - 1)}g \\
        RTG_JAVA_OPTS="-Djava.io.tmpdir=\$PWD/.tmp" rtg mendelian ${args} ${policyArgs} \\
        -i ${vcf} \\
        -o rtgtools.vcf.gz \\
        -t ${sdf} \\
        --pedigree ${ped} \\
        --all-records > native.txt
    detected=\$(rtg version | sed -n 's/^Product: RTG Tools \\([^ ]*\\).*/\\1/p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: rtg_tools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    revision=unavailable
    [ ! -f /opt/triomendelian/revisions/rtg-tools ] || revision=\$(cat /opt/triomendelian/revisions/rtg-tools)
    printf '  source_revision: "%s"\\n  xy_policy_version: "xy-native-v1"\\n' "\$revision" >> task_versions.yml
    """

    stub:
    meta = meta + [tool: 'rtgtools']

    """
    cp ${projectDir}/tests/data/modules/sm/rtgtools.vcf.gz rtgtools.vcf.gz
    echo stub > native.txt
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
