process MERGE_SM {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcfs), path(indices)

    output:
    tuple val(meta), path('merged.vcf.gz'),     emit: vcf
    tuple val(meta), path('merged.vcf.gz.tbi'), emit: index
    tuple val(meta), path('task_versions.yml'), emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-o', '--output', '-O', '--output-type', '-l', '--file-list', '-0', '--missing-to-ref',
            '--force-samples', '--threads'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in bcftools_merge_args; use the pipeline parameter instead'

    """
    # Header-only indexed inputs are valid when no normalized record overlaps the BED.
    counts=()
    for vcf in mother.vcf.gz father.vcf.gz child.vcf.gz; do counts+=("\$(bcftools index -n "\$vcf")"); done
    if [[ "\${counts[*]}" == '0 0 0' ]]; then
        bcftools merge ${args} --print-header mother.vcf.gz father.vcf.gz child.vcf.gz | bcftools view -Oz -o merged.vcf.gz
    else
        bcftools merge ${args} mother.vcf.gz father.vcf.gz child.vcf.gz -Oz -o merged.vcf.gz
    fi
    bcftools index -t merged.vcf.gz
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
    cp ${projectDir}/tests/data/modules/sm/merged.vcf.gz merged.vcf.gz
    cp ${projectDir}/tests/data/modules/sm/merged.vcf.gz.tbi merged.vcf.gz.tbi
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
