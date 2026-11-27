process PHAB {
    conda "${moduleDir}/environment.yml"
    label 'process_high'

    tag { "${meta.label ?: 'analysis'}:${meta.type}" }

    input:
    tuple val(meta), path(mother), path(father), path(child), path(indices), path(bed)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path('phab.vcf.gz'),       emit: vcf
    tuple val(meta), path('task_versions.yml'), emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().split(/[\s'"]+/).any { token ->
        [
            '-r', '--region', '-f', '--reference', '-o', '--output', '--threads', '--maxsize', '--align',
            '--samples', '--mafft-params'
        ].any { option ->
            token == option ||
                token.startsWith(option + '=') ||
                (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option))
        }
    }) error 'Reserved option in phab_args; use the pipeline parameter instead'
    def align = (params.phabAlign != null ? params.phabAlign : params.phab_align) ?: 'mafft'
    if (!(align in ['mafft', 'poa', 'wfa'])) error 'Invalid phab_align'
    def helperHash = (
        file("${projectDir}/bin/empty_trio.py").text +
        file("${projectDir}/bin/merge_phab_parts.py").text +
        file("${projectDir}/bin/split_phab_regions.py").text
    ).hashCode()

    """
    # helper-content: ${helperHash}
    if [ -s ${bed} ]; then
        # Preserve native buffered components; worker count must not change regions.
        cat > phab-extra-args.txt <<'PHAB_EXTRA_ARGS'
${args}
PHAB_EXTRA_ARGS
        python3 ${projectDir}/bin/split_phab_regions.py ${bed} --args-file phab-extra-args.txt
        for p in phab-part.*.bed; do
            echo "PHAB chunk \$p"
            timeout 1800 truvari phab ${args} ${mother} ${father} ${child} \\
                -r \$p \\
                -f ${fasta} \\
                -o "out-\$p.vcf.gz" \\
                --align ${align} \\
                --threads ${task.cpus} \\
                --maxsize ${(params.svMaxSize != null ? params.svMaxSize : params.sv_max_size)} || { echo "PHAB chunk \$p failed" >&2; exit 1; }
        done
        python3 ${projectDir}/bin/merge_phab_parts.py
    else
        python ${projectDir}/bin/empty_trio.py --template ${mother} --output phab.vcf.gz
    fi
    mafft_version=\$(mafft --version 2>&1 | sed -n 's/^v\\([0-9.]*\\).*/\\1/p')
    [ -n "\$mafft_version" ] || mafft_version=unavailable
    detected=\$(truvari version | sed -n 's/.*v\\([0-9][0-9.]*\\).*/\\1/p' || true)
    [ -n "\$detected" ] || detected=unavailable
    cat > task_versions.yml <<'END_VERSIONS'
"${task.process}":
  alignment_backend: ${align}
  mafft_version: "MAFFT_VERSION_PLACEHOLDER"
  tool: truvari
  version: "VERSION_PLACEHOLDER"
  container: "${task.container ?: 'none'}"
END_VERSIONS
    sed -i "s/MAFFT_VERSION_PLACEHOLDER/\$mafft_version/; s/VERSION_PLACEHOLDER/\$detected/" task_versions.yml
    """

    stub:
    """
    cp ${projectDir}/tests/data/modules/sv/phab.vcf.gz phab.vcf.gz
    cat > task_versions.yml <<'END_VERSIONS'
    "${task.process}":
      tool: stub
      version: stub
      container: "${task.container ?: "none"}"
    END_VERSIONS
    """
}
