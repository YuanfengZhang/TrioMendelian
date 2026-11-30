process STRATIFY_PREPARE {
    cache 'deep'
    conda "${moduleDir}/environment.yml"
    input:
    path manifest, stageAs: 'manifest.tsv'
    path beds, stageAs: 'bed???????'
    path builder, stageAs: 'prepare.py'
    output:
    path 'intervals.tsv', emit: index
    script:
    def nativeHash = NativeSources.digest(new File(projectDir.toString()), ["tools/stratify-prepare", "scripts/install_py2c_cli.sh"])
    """
    # native-content: ${nativeHash}
    if [ -n "\${TRIOMENDELIAN_ANNOTATE_PREFIX:-}" ]; then
        unset LD_LIBRARY_PATH
        export PATH="\$TRIOMENDELIAN_ANNOTATE_PREFIX/bin:\$PATH"
    elif ! command -v stratify-prepare-sort >/dev/null; then
        bash "${projectDir}/scripts/install_py2c_cli.sh" stratify-prepare-sort .native-bin
        export PATH="\$PWD/.native-bin:\$PATH"
    fi
    python3 prepare.py manifest.tsv intervals.tsv bed???????
    """
}
