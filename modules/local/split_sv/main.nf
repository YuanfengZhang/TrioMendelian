process SPLIT_SV {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcf)

    path targetBeds, stageAs: 'targets/*'

    output:
    tuple val(meta), path('split.vcf.gz'), emit: evidence
    tuple val(meta), path('mother.vcf'), path('father.vcf'), path('child.vcf'),                            emit: vcfs
    tuple val(meta), path('phab.split.metrics.json'),                                                             emit: metrics
    tuple val(meta), path('mother.vcf'), path('father.vcf'), path('child.vcf'), path('jasmine.empty.vcf'), emit: jasmine
    tuple val(meta), path('task_versions.yml'),                                                                   emit: versions

    script:
    def select = targetBeds ? '-Ou | bcftools view --no-version --targets-overlap 1 -T targets/*' : ''
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-m', '--multiallelics', '-o', '--output', '-O', '--output-type', '--threads'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in split_norm_args; use the pipeline parameter instead'
    def helperHash = (
        file("${projectDir}/bin/trio_utils.py").text +
        file("${projectDir}/bin/empty_trio.py").text
    ).hashCode()

    """
    # helper-content: ${helperHash}
    bcftools norm ${args} -m -any ${vcf} ${select} -Oz -o split.vcf.gz
    python3 ${projectDir}/bin/trio_utils.py sv-split --input split.vcf.gz
    python3 ${projectDir}/bin/empty_trio.py --template mother.vcf --output jasmine.empty.vcf --jasmine-names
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
    """
    cp ${projectDir}/tests/data/modules/sv/mother.vcf ${projectDir}/tests/data/modules/sv/father.vcf ${projectDir}/tests/data/modules/sv/child.vcf .
    cp ${projectDir}/tests/data/modules/sv/jasmine.empty.vcf jasmine.empty.vcf
    cp ${vcf} split.vcf.gz
    echo '{}' > phab.split.metrics.json
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
