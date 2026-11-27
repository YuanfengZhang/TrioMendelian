process JASMINE_MERGE {
    label 'process_medium'

    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(mother), path(father), path(child), path(empty)

    output:
    tuple val(meta), path('jasmine.vcf'), emit: result
    tuple val(meta), path('task_versions.yml'),             emit: versions

    script:
    if (task.memory < 2.GB) {
        error 'RTG and Jasmine require task memory of at least 2 GB (1 GB heap plus 1 GB non-heap headroom)'
    }
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        token = token.replaceFirst(/^--?/, '');
        [
            'file_list', 'out_file', 'max_dist', 'min_support', 'threads', 'output_genotypes',
            'ignore_genotypes', 'default_zero_genotype', 'preprocess_only', 'postprocess_only'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in jasmine_args; use the pipeline parameter instead'
    meta = meta + [tool: 'jasmine']

    """
    mkdir -p .tmp
    export JAVA_TOOL_OPTIONS="-Xmx${Math.max(1, task.memory.toGiga() - 1)}g -Djava.io.tmpdir=\$PWD/.tmp"
    printf '%s\\n' '${mother}' '${father}' '${child}' > list.txt
    if awk '!/^#/ { found=1 } END { exit !found }' mother.vcf father.vcf child.vcf; then
        jasmine ${args} file_list=list.txt out_file=jasmine.vcf max_dist=${(params.svDistance != null ? params.svDistance : params.sv_distance)} \\
            min_support=1 threads=1 \\
            --output_genotypes > jasmine.log 2>&1
    else
        cp ${empty} jasmine.vcf
        echo 'No supported SV records: emitted empty trio VCF' > jasmine.log
    fi
    cat jasmine.log
    if /bin/grep -Eq 'Exception|Error' jasmine.log; then exit 1; fi
    detected=\$(jasmine --version 2>&1 | sed -n 's/^Jasmine version //p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  tool: jasmine
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    meta = meta + [tool: 'jasmine']

    """
    cp ${empty} jasmine.vcf
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
