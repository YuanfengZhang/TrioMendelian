process NORMALIZE_SM {
    conda "${moduleDir}/environment.yml"
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }
    label 'process_medium'

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(fasta), path(fai)

    path targetBeds, stageAs: 'targets/*'

    output:
    tuple val(meta), path("${meta.role}.pre.vcf.gz"), path("${meta.role}.pre.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path('task_versions.yml'),                                                              emit: versions

    script:
    def select = targetBeds ? '-Ou | bcftools view --no-version --targets-overlap 1 -T targets/*' : ''
    def role = meta.role

    """
    mkdir -p .tmp
    export TMPDIR="\$PWD/.tmp"
    pre.py "${vcf}" primitives.vcf.gz -r ${fasta} --leftshift --decompose --keep-hom-ref --gender none --threads 1
    # pre.py writes REF + ALT depths but declares FORMAT/AD as Number=A.
    bcftools view --no-version -h primitives.vcf.gz | sed 's/^##FORMAT=<ID=AD,Number=A,/##FORMAT=<ID=AD,Number=R,/' > primitives.hdr
    bcftools reheader -h primitives.hdr -o primitives.ad.vcf.gz primitives.vcf.gz
    bcftools norm --no-version -m -any primitives.ad.vcf.gz ${select} -Oz -o ${role}.pre.vcf.gz
    bcftools index -ft ${role}.pre.vcf.gz
    detected=\$(pre.py --version 2>&1 | tail -1)
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}:${meta.role}":
  tool: hap.py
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
