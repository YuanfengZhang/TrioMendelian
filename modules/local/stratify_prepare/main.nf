process STRATIFY_PREPARE {
    publishDir "${params.outdir}/stratification", mode: 'copy'
    cache 'deep'
    conda "${moduleDir}/environment.yml"

    input:
    path manifest, stageAs: 'manifest.tsv'
    path beds, stageAs: 'bed???????'
    path builder, stageAs: 'prepare.py'
    path parallelBuilder, stageAs: 'parallel_prepare.py'

    output:
    path 'regions.parquet', emit: index

    script:
    def nativeHash = NativeSources.digest(new File(projectDir.toString()), ["tools/stratify-prepare", "scripts/install_native_cli.sh"])
    """
    # native-content: ${nativeHash}
    if [ -n "\${TRIOMENDELIAN_ANNOTATE_PREFIX:-}" ]; then
        unset LD_LIBRARY_PATH
        export PATH="\$TRIOMENDELIAN_ANNOTATE_PREFIX/bin:\$PATH"
    elif ! command -v stratify-prepare-sort >/dev/null; then
        bash "${projectDir}/scripts/install_native_cli.sh" stratify-prepare-sort .native-bin
        export PATH="\$PWD/.native-bin:\$PATH"
    fi
    set -o pipefail
    python3 parallel_prepare.py --workers ${task.cpus} prepare.py manifest.tsv bed??????? |
        bash "${projectDir}/bin/stratify-index" pack regions.parquet
    """
}
