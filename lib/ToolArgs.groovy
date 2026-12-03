/** Extra arguments are argv data, never shell source. */
class ToolArgs {
    private static final Map RESERVED = [
        annotate_sort_args: [
            '-T', '--temp-dir', '-o', '--output', '-O', '--output-type'
        ],
        bcftools_mendelian_args: [
            '--child-sex', '--par-dir', '--ypar-masked',
            '-o', '--output', '-O', '--output-type', '--threads', '-P', '--ped', '-p', '--pfm', '--rules',
            '--rules-file', '-m', '--mode', '--'
        ],
        bcftools_mendelian_plugin_args: [
            '--child-sex', '--par-dir', '--ypar-masked',
            '-P', '--ped', '-p', '--pfm', '--rules', '--rules-file', '-m', '--mode', '--'
        ],
        bcftools_merge_args: [
            '-o', '--output', '-O', '--output-type', '-l', '--file-list', '-0', '--missing-to-ref',
            '--force-samples', '--threads'
        ],
        bcftools_reheader_args: [
            '-s', '--samples', '-o', '--output', '-h', '--header', '-f', '--fai', '-T', '--temp-prefix',
            '--threads'
        ],
        jasmine_args: [
            'file_list', 'out_file', 'max_dist', 'min_support', 'threads', 'output_genotypes',
            'ignore_genotypes', 'default_zero_genotype', 'preprocess_only', 'postprocess_only'
        ],
        phab_args: [
            '-r', '--region', '-f', '--reference', '-o', '--output', '--threads', '--maxsize', '--align',
            '--samples', '--mafft-params'
        ],
        prepare_norm_args: [
            '-c', '--check-ref', '-f', '--fasta-ref', '-o', '--output', '-O', '--output-type', '--threads',
            '-m', '--multiallelics'
        ],
        prepare_sort_args: [
            '-T', '--temp-dir', '-o', '--output', '-O', '--output-type'
        ],
        prepare_view_args: [
            '-s', '--samples', '-S', '--samples-file', '-o', '--output', '-O', '--output-type',
            '-T', '--targets-file', '--threads', '--force-samples'
        ],
        rtg_format_args: [
            'RTG_MEM', 'RTG_JAVA', 'RTG_JAVA_OPTS', '-o', '--output', '-i', '--input', '-f', '--format',
            '--sex', '--pedigree'
        ],
        rtg_mendelian_args: [
            'RTG_MEM', 'RTG_JAVA', 'RTG_JAVA_OPTS', '-i', '--input', '-o', '--output', '-t', '--template',
            '--child-sex', '--par-dir', '--ypar-masked',
            '--pedigree', '--all-records', '--remove', '--output-consistent', '--output-inconsistent', '-l',
            '--lenient', '-Z', '--no-gzip'
        ],
        samtools_faidx_args: [
            '-o', '--output', '-r', '--region-file', '-n', '--length', '-i', '--reverse-complement', '-f',
            '--fastq', '--fai-idx', '--gzi-idx', '-@', '--threads'
        ],
        split_norm_args: [
            '-m', '--multiallelics', '-o', '--output', '-O', '--output-type', '--threads'
        ],
        vbt_args: [
            '--child-sex', '--par-dir', '--ypar-masked',
            '-mother', '-father', '-child', '-ref', '-outDir', '-filter', '-no-call', '-thread-count'
        ],
    ]

    static String render(String policy, Object raw) {
        if (!RESERVED.containsKey(policy)) throw new IllegalArgumentException("Unknown tool option policy: ${policy}")
        List<String> words = splitWords(raw?.toString() ?: '')
        words.each { word ->
            String token = policy == 'jasmine_args' ? word.replaceFirst(/^--?/, '') : word
            if (RESERVED[policy].any { option -> token == option || token.startsWith(option + '=') ||
                    (option ==~ /-[A-Za-z@0-9]/ && token.startsWith(option)) }) {
                throw new IllegalArgumentException("Reserved option in ${policy}: ${word}; use the pipeline parameter instead")
            }
        }
        return words.collect { word -> word ==~ /[A-Za-z0-9_@%+=:,\.\/-]+/ ? word : "'" + word.replace("'", "'\\''") + "'" }.join(' ')
    }

    // Quotes group words. Inside double quotes, preserve backslashes before ordinary characters.
    private static List<String> splitWords(String text) {
        if (text.contains('\n') || text.contains('\r') || text.indexOf(0) >= 0)
            throw new IllegalArgumentException('Tool options must be a single line')
        List<String> words = []
        StringBuilder word = new StringBuilder()
        String quote = ''
        boolean started = false
        for (int i = 0; i < text.length(); i++) {
            String c = text.substring(i, i + 1)
            if (!quote && Character.isWhitespace(c.charAt(0))) {
                if (started) words.add(word.toString())
                word.setLength(0)
                started = false
                continue
            }
            started = true
            if (c == '\\' && quote != "'") {
                if (++i == text.length()) throw new IllegalArgumentException('Trailing backslash in tool options')
                String next = text.substring(i, i + 1)
                if (quote && !(next in ['"', '\\', '$', '`'])) word.append(c)
                word.append(next)
            } else if (quote && c == quote) {
                quote = ''
            } else if (!quote && c in ['"', "'"]) {
                quote = c
            } else {
                word.append(c)
            }
        }
        if (quote) throw new IllegalArgumentException('Unclosed quote in tool options')
        if (started) words.add(word.toString())
        return words
    }
}
