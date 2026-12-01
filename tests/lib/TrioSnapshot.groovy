import groovy.json.JsonSlurper
import java.security.MessageDigest
import java.util.zip.GZIPInputStream

/** Stable scientific output projection shared by component suites. */
class TrioSnapshot {
    static Map project(Map outputs) {
        outputs.findAll { key, value -> !(key.toString() ==~ /[0-9]+/) }
            .collectEntries { key, value ->
                [(key): stable(value).sort { a, b -> a.toString() <=> b.toString() }]
            }
    }

    static Object stable(Object value) {
        if (value instanceof Map) {
            return value.collectEntries { key, item -> [(key): key.toString() == 'outdir' ? '<analysis-output-directory>' : stable(item)] }
        }
        if (value instanceof Collection) {
            // Preserve tuple positions; only outer channel emissions are sorted.
            return value.collect { stable(it) }
        }
        File candidate = new File(value.toString())
        if (!candidate.exists()) return value
        if (candidate.isDirectory()) {
            def projection = [name: candidate.name, entries: candidate.list().sort()]
            // VBT now emits a directory. Keep the trio genotypes and native decisions under test.
            def trio = candidate.listFiles().findAll { it.name.endsWith('trio.vcf') }
            if (trio) {
                assert trio.size() == 1
                projection.trio = stable(trio.first())
            }
            return projection
        }
        if (candidate.name.endsWith('.vcf.gz') || candidate.name.endsWith('.vcf')) {
            InputStream stream = candidate.name.endsWith('.gz') ?
                new GZIPInputStream(new FileInputStream(candidate)) :
                new FileInputStream(candidate)
            List lines
            try {
                lines = stream.getText('UTF-8').readLines()
            } finally {
                stream.close()
            }
            return [name: candidate.name, records: lines.findAll { !it.startsWith('##') }.sort()]
        }
        if (candidate.name.endsWith('.json') && candidate.name != 'run_parameters.json') {
            return [name: candidate.name, content: new JsonSlurper().parse(candidate)]
        }
        if (candidate.name.endsWith('.fa') || candidate.name.endsWith('.fasta')) {
            return [
                name:   candidate.name,
                sha256: MessageDigest.getInstance('SHA-256').digest(candidate.bytes).encodeHex().toString()
            ]
        }
        if (['.tsv', '.md', '.ped', '.bed', '.fai'].any { candidate.name.endsWith(it) }) {
            return [name: candidate.name, lines: candidate.readLines().collect { it == '' ? '<blank-line>' : it }.sort()]
        }
        return [name: candidate.name]
    }

    static void assertXYDecisions(Object path) {
        def expected = [
            'chrX:1':   ['not_evaluable', 'unclassified_region'],
            'chrX:40':  ['not_evaluable', 'par_requires_ypar_masked'],
            'chrX:100': ['not_evaluable', 'boundary_crossing'],
            'chrX:201': ['consistent', 'pass'],
            'chrX:250': ['violation', 'mendelian_violation'],
            'chrX:301': ['not_evaluable', 'required_gt_missing'],
            'chrX:501': ['not_evaluable', 'haploid_heterozygous'],
            'chrY:201': ['consistent', 'pass'],
            'chrY:401': ['violation', 'mendelian_violation']
        ]
        def rows = stable(path).records.findAll { !it.startsWith('#') }
        assert rows.size() == expected.size()
        def observed = rows.collectEntries { row ->
            def fields = row.split('\t')
            def info = fields[7].split(';').findAll { it.contains('=') }.collectEntries { it.split('=', 2).toList() }
            [(fields[0] + ':' + fields[1]): [info.MC_STATUS, info.MC_REASON]]
        }
        assert observed == expected
    }

    static void assertVersions(Map outputs) {
        assert outputs.versions
        outputs.versions.each { item ->
            def path = item instanceof Collection && item[0] instanceof Map ? item[1] : item
            String text = new File(path.toString()).text
            assert text.contains('version:')
            assert text.contains('container:')
            assert !text.contains('VERSION_PLACEHOLDER')
        }
    }
}
