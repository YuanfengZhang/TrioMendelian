process NORMALIZE_SM {
    conda "${moduleDir}/environment.yml"
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }
    label 'process_medium'

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.role}.pre.vcf.gz"), path("${meta.role}.pre.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path('task_versions.yml'),                                                              emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-m', '--multiallelics', '-f', '--fasta-ref', '-c', '--check-ref', '-o', '--output', '-O',
            '--output-type', '--threads'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in bcftools_norm_args; use the pipeline parameter instead'
    def role = meta.role

    """
    # hap.py pre.py segfaults on record-dense contigs (chrY DeepVariant ref-call
    # runs, crash window drifts between runs) and its partial-credit logic drops
    # QUAL=0 records, both of which lose data for trio analysis. bcftools norm
    # -m -any gives the same decompose + left-align normalization without
    # either problem (16,810 in / 16,810 out on the crashing region).
    bcftools norm ${args} -m -any -f ${fasta} ${vcf} -Oz -o ${role}.pre.vcf.gz
    bcftools index -t ${role}.pre.vcf.gz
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
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz ${meta.role}.pre.vcf.gz
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz.tbi ${meta.role}.pre.vcf.gz.tbi
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}:${meta.role}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
