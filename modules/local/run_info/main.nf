process RUN_INFO {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(versionFiles, stageAs: 'versions??/*')
    val tools
    val mergers
    val parBeds

    output:
    tuple val(meta), path('run_parameters.json'), emit: parameters
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def versionPaths = versionFiles instanceof Collection ? versionFiles : [versionFiles]
    def helperHash = file("${projectDir}/bin/collect_versions.py").text.hashCode()
    def phabAlign  = (params.phabAlign != null ? params.phabAlign : params.phab_align)
    def childSex   = meta.child_sex
    def normalized = params.collectEntries { key, value ->
        def canonical = key.toString().replaceAll(/([A-Z])/) { all, letter -> '_' + letter.toLowerCase() }
        [(canonical): value]
    }
    params.each { key, value ->
        if (key.toString() ==~ /.*[A-Z].*/) {
            def canonical = key.toString().replaceAll(/([A-Z])/) { all, letter -> '_' + letter.toLowerCase() }
            normalized[canonical] = value
        }
    }
    def info       = groovy.json.JsonOutput.toJson(normalized + meta + [
        phab_align          : phabAlign,
        effective_phab_align: phabAlign,
        effective_child_sex : childSex,
        effective_sm_tools  : tools,
        effective_sv_merge  : mergers,
        effective_gender    : childSex,
        xy_enabled          : (childSex in ['male', 'female']) && parBeds.size() == 4,
        par_beds            : parBeds.collect { it.toString() }
    ]).bytes.encodeBase64().toString()

    """
    # helper-content: ${helperHash}
    echo '${info}' | base64 -d > run_parameters.json
    python3 ${projectDir}/bin/collect_versions.py \\
        --nextflow '${nextflow.version}' \\
        --pipeline '${workflow.manifest.version}' ${versionPaths.collect { "'${it}'" }.join(' ')} > \\
        versions.yml
    """

    stub:
    def versionPaths = versionFiles instanceof Collection ? versionFiles : [versionFiles]
    """
    echo '{}' > run_parameters.json
    cat ${versionPaths.collect { "'${it}'" }.join(' ')} > versions.yml
    """
}
