// Run with Groovy and lib/ on the classpath. Assert actual Bash argv boundaries.
def allowed = '''--filter 'a b' "" x\\ y "a'b" '$HOME' '*' '''
def rendered = ToolArgs.render('prepare_view_args', allowed)
def probe = ['bash', '-c', "set -- ${rendered}; printf '%s\\0' \"\$@\""].execute()
assert new String(probe.inputStream.bytes, 'UTF-8').split('\u0000', -1).toList() ==
    ['--filter', 'a b', '', 'x y', "a'b", '$HOME', '*', '']
assert probe.waitFor() == 0
assert ToolArgs.render('prepare_view_args', null) == ''
assert ToolArgs.render('prepare_view_args', '-t chr1') == '-t chr1'
assert ToolArgs.render('bcftools_mendelian_plugin_args', '--verbosity 3') == '--verbosity 3'
def rejected = [
    samtools_faidx_args: '-@4', prepare_view_args: '-sM', prepare_norm_args: '--check-ref=e',
    prepare_sort_args: '--temp-dir=x', bcftools_reheader_args: '-s', bcftools_merge_args: '--missing-to-ref',
    annotate_sort_args: '-oout', split_norm_args: '-many', jasmine_args: '--max_dist=1',
    phab_args: '--align=wfa', rtg_format_args: 'RTG_MEM=8G', rtg_mendelian_args: '--lenient',
    vbt_args: '-father', bcftools_mendelian_args: '--output=x', bcftools_mendelian_plugin_args: '--mode=d'
]
rejected.each { policy, token ->
    try {
        ToolArgs.render(policy, "--unrelated 1 ${token}")
        assert false: policy
    } catch (IllegalArgumentException expected) { assert expected.message.contains(policy) }
}
["'unclosed", 'trailing\\', 'two\nlines'].each { raw ->
    try { ToolArgs.render('phab_args', raw); assert false: raw }
    catch (IllegalArgumentException expected) { assert expected.message }
}
