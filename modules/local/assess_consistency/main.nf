process ASSESS_CONSISTENCY {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}${meta.role ? ':' + meta.role : ''}" }
    memory { (meta.tool == 'vbt' ? 12.GB : 4.GB) * task.attempt }

    input:
    tuple val(meta), path(vcf), path(original)
    path parBeds, stageAs: 'xy_resources/*'

    output:
    tuple val(meta), path('trio.annotated.vcf.gz'), path('trio.annotated.vcf.gz.tbi'), emit: annotated
    tuple val(meta), path('child.xy.scored.vcf'), optional: true, emit: child_xy
    tuple val(meta), path('metrics.json'),                                             emit: metrics
    tuple val(meta), path('metrics.tsv'),                                              emit: table
    tuple val(meta), path('task_versions.yml'),                                        emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-T', '--temp-dir', '-o', '--output', '-O', '--output-type'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in annotate_sort_args; use the pipeline parameter instead'
    def childSex   = meta.child_sex
    def mode       = meta.type
    def tool       = meta.tool
    def helperHash = NativeSources.digest(new File(projectDir.toString()), [
        'bin/trio_utils.py',
        'bin/evaluate_mendelian.py',
        'bin/prepare_native.py',
        'bin/sv_reference.py',
        'bin/sm_reference.py',
        'bin/vbt_child_xy.py',
        'bin/xy_inheritance.py',
        'tools/trio-evaluate',
        'scripts/install_native_cli.sh',
    ])
    def bedArgs    = parBeds ? '--par-beds ' + parBeds.collect { "'${it}'" }.join(' ') : ''
    def missArgs = meta.miss_as_ref ? '--miss-as-ref' : ''
    def maskedArgs = meta.ypar_masked ? '--ypar-masked' : ''
    def nativeXyArgs = tool == 'vbt' ? "--native-xy-dir ${vcf}" : ''
    def smProof = mode == 'sm' && meta.miss_as_ref
    def orig       = tool == 'vbt' ? "--original ${smProof ? 'merged.proven.vcf.gz' : original}" : ''
    def recover = mode == 'sv' && original instanceof Collection
    def entry      = mode == 'sv' ? "${projectDir}/bin/evaluate_mendelian.py" : "${projectDir}/bin/trio_utils.py evaluate"

    """
    # helper-content: ${helperHash}
    if [ -n "\${TRIOMENDELIAN_ANNOTATE_PREFIX:-}" ]; then
        unset LD_LIBRARY_PATH BCFTOOLS_PLUGINS
        export PATH="/opt/happy/bin:\$TRIOMENDELIAN_ANNOTATE_PREFIX/bin:\$PATH"
    elif ! command -v trio-evaluate >/dev/null; then
        bash "${projectDir}/scripts/install_native_cli.sh" trio-evaluate .native-bin
        export PATH="\$PWD/.native-bin:\$PATH"
    fi
    if [ '${recover}' = 'true' ]; then
        python3 ${projectDir}/bin/prepare_native.py --input ${vcf} --tool ${tool} --output renamed.vcf
        python3 ${projectDir}/bin/sv_reference.py ${tool} renamed.vcf split.vcf.gz scoring.vcf ${missArgs} ${bedArgs}
        bcftools sort ${args} scoring.vcf -T .tmp/sort -Oz -o sorted.vcf.gz
    elif [ '${tool}' = 'vbt' ] || [ '${tool}' = 'jasmine' ]; then
        python3 ${projectDir}/bin/prepare_native.py --input ${tool == 'vbt' ? "${vcf}/*trio.vcf" : vcf} --tool ${tool} --output renamed.vcf
        bcftools sort ${args} renamed.vcf -T .tmp/sort -Oz -o sorted.vcf.gz
    else
        bcftools sort ${args} ${vcf} -T .tmp/sort -Oz -o sorted.vcf.gz
    fi
    if [ '${smProof}' = true ]; then
        bcftools index -ft merged.vcf.gz
        python3 ${projectDir}/bin/sm_reference.py merged.vcf.gz ${tool == 'vbt' ? 'merged.proven.vcf.gz' : 'scored.vcf.gz'} ${tool == 'vbt' ? '' : '--native sorted.vcf.gz'} ${bedArgs}
        ${tool == 'vbt' ? 'bcftools index -ft merged.proven.vcf.gz' : 'mv scored.vcf.gz sorted.vcf.gz'}
    fi
    tabix -f -p vcf sorted.vcf.gz
    python3 ${entry} --input sorted.vcf.gz --tool ${tool} --sex ${childSex} ${orig} ${missArgs} ${bedArgs} ${maskedArgs} ${nativeXyArgs}
    if [ '${smProof && tool == 'vbt'}' = true ]; then test -s child.xy.scored.vcf; fi
    detected=\$(bcftools --version | sed -n '1s/.* //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}:${meta.tool}":
  tool: bcftools
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/sm/annotated.vcf.gz trio.annotated.vcf.gz
    cp ${projectDir}/tests/data/modules/sm/annotated.vcf.gz.tbi trio.annotated.vcf.gz.tbi
    cp ${projectDir}/tests/data/modules/sm/metrics.json metrics.json
    printf 'tool\\ttotal\\n${meta.tool}\\t5\\n' > metrics.tsv
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}:${meta.tool}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
