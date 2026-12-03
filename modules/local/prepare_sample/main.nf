process PREPARE_SAMPLE {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }

    input:
    tuple val(meta), path(vcf, stageAs: 'input.vcf'), val(sample)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.role}.input.vcf.gz"), path("${meta.role}.input.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.role}.raw.vcf.gz"), path("${meta.role}.raw.vcf.gz.tbi"), optional: true, emit: raw
    tuple val(meta), path('*.mapping.tsv'),                                                                      emit: mapping
    tuple val(meta), path('task_versions.yml'),                                                                  emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-s', '--samples', '-S', '--samples-file', '-o', '--output', '-O', '--output-type',
            '-T', '--targets-file', '--threads', '--force-samples'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in prepare_view_args; use the pipeline parameter instead'
    def args_norm = task.ext.args_norm ?: ''
    if (args_norm.toString().split(/[\s'"]+/).any { token ->
        [
            '-c', '--check-ref', '-f', '--fasta-ref', '-o', '--output', '-O', '--output-type', '--threads',
            '-m', '--multiallelics'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in prepare_norm_args; use the pipeline parameter instead'
    def args_sort = task.ext.args_sort ?: ''
    if (args_sort.toString().split(/[\s'"]+/).any { token ->
        [
            '-T', '--temp-dir', '-o', '--output', '-O', '--output-type'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in prepare_sort_args; use the pipeline parameter instead'
    def role   = meta.role
    def sourceTag = meta.type == 'sv' ? '--old-rec-tag TRIO_ORIG' : ''

    """
    bcftools query -l ${vcf} > names.txt
    selected='${sample}'
    if [ -z "\$selected" ]; then
        [ "\$(wc -l < names.txt)" -eq 1 ] || { echo 'Each --${role} input must contain exactly one sample; split multi-sample VCFs before running' >&2; exit 1; }
        selected=\$(cat names.txt)
    fi
    if [ '${meta.miss_as_ref ?: false}' = true ]; then
        bcftools view -s "\$selected" ${vcf} -Ou | bcftools sort -T .tmp/raw -Oz -o ${role}.raw.vcf.gz
        bcftools index -t ${role}.raw.vcf.gz
    fi
    # Drop records on contigs absent from the reference (e.g. chrM/decoy) before
    # bcftools norm -c e, which fails to fetch their reference sequence. The
    # two-column fai is expanded to a three-column region whitelist for -T.
    cut -f1,2 ${fai} | python3 -c 'import sys
for line in sys.stdin:
    c, n = line.split()[:2]
    print(c + "\t0\t" + n)' > keep.bed
    bcftools view ${args} \\
        -s "\$selected" ${vcf} \\
        -Ou \\
        | bcftools view \\
        -T keep.bed \\
        -Ou \\
        | bcftools norm ${args_norm} \\
        -c e ${sourceTag} \\
        -f ${fasta} \\
        -Ou \\
        | bcftools sort ${args_sort} \\
        -T .tmp/sort \\
        -Oz \\
        -o ${role}.input.vcf.gz
    bcftools index -t ${role}.input.vcf.gz
    printf 'role\\toriginal_sample\\n${role}\\t%s\\n' "\$selected" > ${role}.mapping.tsv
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
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz ${meta.role}.input.vcf.gz
    cp ${projectDir}/tests/data/modules/sm/${meta.role}.vcf.gz.tbi ${meta.role}.input.vcf.gz.tbi
    printf 'role\\toriginal_sample\\n${meta.role}\\t${meta.role}\\n' > ${meta.role}.mapping.tsv
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}:${meta.role}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
