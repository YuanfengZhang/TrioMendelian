process RUN_INFO {
    conda "${moduleDir}/environment.yml"
    label 'process_single'
    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(versionFiles, stageAs: 'versions??/*')
    val tools
    val mergers
    path parBeds, stageAs: 'xy_resources/*'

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
        xy_enabled          : (childSex in ['male', 'female']) && parBeds.size() >= 4,
        xy_policy_version   : 'xy-native-v1',
        ypar_masked_declaration: meta.ypar_masked,
        evaluation_method   : meta.type == 'sm' ? 'forked_native_annotations' : 'independent_python_sitewise_after_sv_merge',
        xy_tools_image      : params.xy_tools_image ?: 'triomendelian:local',
        declaration_verified: false,
        par_beds            : parBeds.collect { it.toString() }
    ]).bytes.encodeBase64().toString()

    """
    # helper-content: ${helperHash}
    echo '${info}' | base64 -d > run_parameters.json
    python3 - <<'PYINFO'
import hashlib
import json
from pathlib import Path
p = Path('run_parameters.json')
info = json.loads(p.read_text())
info['xy_resource_hashes'] = [{'file': f.name, 'sha256': hashlib.sha256(f.read_bytes()).hexdigest()}
                             for f in sorted(Path('xy_resources').glob('*')) if f.is_file()]
p.write_text(json.dumps(info, indent=2) + chr(10))
PYINFO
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
