import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.security.MessageDigest

/** Offline CSV validation and canonical analysis identities. */
class TrioInputs {
    static final List COLUMNS = ['child', 'mother', 'father', 'child_gender', 'type', 'outdir']

    /** Preserve quoted paths when inspecting the original command for explicit overrides. */
    static List<String> commandTokens(String command) {
        List<String> tokens = []
        StringBuilder token = new StringBuilder()
        char quote = (char) 0
        boolean escaped = false
        boolean started = false
        command.each { character ->
            char c = character as char
            if (escaped) { token.append(c); escaped = false; started = true }
            else if (c == (char) 92 && quote != (char) 39) { escaped = true; started = true }
            else if (quote != (char) 0) {
                if (c == quote) quote = (char) 0
                else token.append(c)
            } else if (c == (char) 34 || c == (char) 39) { quote = c; started = true }
            else if (Character.isWhitespace(c)) {
                if (started) { tokens.add(token.toString()); token.setLength(0); started = false }
            } else { token.append(c); started = true }
        }
        if (escaped) token.append((char) 92)
        if (started) tokens.add(token.toString())
        tokens
    }

    // RFC-style quoted fields; validate raw shapes before splitCsv turns headers into maps.
    static List<List<String>> records(String source) {
        String text = source.startsWith('﻿') ? source.substring(1) : source
        List rows = []
        List row = []
        StringBuilder cell = new StringBuilder()
        boolean quoted = false
        boolean closed = false
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i)
            if (quoted) {
                if (c == '"' as char) {
                    if (i + 1 < text.length() && text.charAt(i + 1) == '"' as char) {
                        cell.append('"'); i++
                    } else { quoted = false; closed = true }
                } else cell.append(c)
            } else if (c == '"' as char) {
                if (cell.length() || closed) throw new IllegalArgumentException('Malformed CSV quote')
                quoted = true
            } else if (c == ',' as char || c == '\n' as char || c == '\r' as char) {
                row.add(cell.toString()); cell.setLength(0); closed = false
                if (c != ',' as char) {
                    if (c == '\r' as char && i + 1 < text.length() && text.charAt(i + 1) == '\n' as char) i++
                    rows.add(row); row = []
                }
            } else {
                if (closed) throw new IllegalArgumentException('Unexpected text after CSV quote')
                cell.append(c)
            }
        }
        if (quoted) throw new IllegalArgumentException('Unterminated CSV quote')
        if (cell.length() || row || closed) { row.add(cell.toString()); rows.add(row) }
        if (!rows || rows[0].size() != 6 || rows[0].unique(false).size() != 6 || rows[0].toSet() != COLUMNS.toSet()) {
            throw new IllegalArgumentException('CSV header must contain exactly: ' + COLUMNS.join(','))
        }
        if (rows.size() < 2) throw new IllegalArgumentException('CSV contains no analysis rows')
        rows.drop(1).eachWithIndex { values, index ->
            if (values.size() != 6) throw new IllegalArgumentException("CSV row ${index + 2}: expected 6 fields, found ${values.size()}")
        }
        rows
    }

    static Path canonical(Path path) {
        Path absolute = path.toAbsolutePath().normalize()
        if (Files.exists(absolute)) return absolute.toRealPath()
        Path parent = absolute.parent
        if (parent == null) return absolute
        canonical(parent).resolve(absolute.fileName).normalize()
    }

    static boolean overlaps(Path a, Path b) { a.startsWith(b) || b.startsWith(a) }

    static Path inputFile(Object value, Path base, String context) {
        if (value == null || !value.toString().trim()) throw new IllegalArgumentException("${context}: empty path")
        Path raw = Paths.get(value.toString())
        Path path = canonical(raw.isAbsolute() ? raw : base.resolve(raw))
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
            throw new IllegalArgumentException("${context}: not a readable regular file: ${value}")
        }
        path
    }

    static Map analysis(Map values, Path base, int row) {
        COLUMNS.each { column ->
            if (!values[column]?.toString()?.trim()) throw new IllegalArgumentException("CSV row ${row}, ${column}: empty value")
        }
        if (!(values.type in ['sm', 'sv'])) throw new IllegalArgumentException("CSV row ${row}, type: expected sm or sv, got ${values.type}")
        if (!(values.child_gender in ['male', 'female', 'unknown'])) throw new IllegalArgumentException("CSV row ${row}, child_gender: invalid ${values.child_gender}")
        Map meta = [type: values.type, child_sex: values.child_gender, csv_row: row]
        ['mother', 'father', 'child'].each { role -> meta[role] = inputFile(values[role], base, "CSV row ${row}, ${role}").toString() }
        Path output = Paths.get(values.outdir.toString())
        meta.outdir = canonical(output.isAbsolute() ? output : base.resolve(output)).toString()
        def identity = [meta.mother, meta.father, meta.child, meta.type, meta.child_sex, meta.outdir]
        def digest = MessageDigest.getInstance('MD5')
        identity.each { String value ->
            byte[] bytes = value.getBytes('UTF-8')
            digest.update("${bytes.length}:".getBytes('UTF-8'))
            digest.update(bytes)
        }
        meta.id = digest.digest().encodeHex().toString()
        String childName = Paths.get(values.child.toString()).fileName.toString().replaceFirst(/(?i)\.vcf(?:\.gz)?$/, '')
        meta.label = "${row == 1 ? 'direct' : 'row' + row}:${childName}"
        meta
    }

    static void destinations(List rows, Path report, Path project, Path work, List resources) {
        Path reserved = canonical(report.resolve('pipeline_info'))
        List forbidden = ['bin', 'lib', 'modules', 'subworkflows', 'workflows', 'conf', 'tests', 'assets', 'docs', 'resources', '.git'].collect { canonical(project.resolve(it)) }
        forbidden.add(canonical(work))
        rows.eachWithIndex { meta, i ->
            Path output = Paths.get(meta.outdir)
            if (Files.exists(output) && !Files.isDirectory(output)) throw new IllegalArgumentException("CSV row ${meta.csv_row}, outdir: not a directory: ${output}")
            if (output == canonical(report) || overlaps(output, reserved)) throw new IllegalArgumentException("CSV row ${meta.csv_row}, outdir: overlaps batch reports: ${output}")
            if (output == canonical(project) || forbidden.any { overlaps(output, it) }) throw new IllegalArgumentException("CSV row ${meta.csv_row}, outdir: overlaps source/work directory: ${output}")
            List inputs = rows.collectMany { [it.mother, it.father, it.child] } + resources
            if (inputs.any { overlaps(output, canonical(Paths.get(it.toString()))) }) throw new IllegalArgumentException("CSV row ${meta.csv_row}, outdir: overlaps an input file: ${output}")
            rows.take(i).each { other ->
                if (overlaps(output, Paths.get(other.outdir))) throw new IllegalArgumentException("CSV row ${meta.csv_row}, outdir: overlaps row ${other.csv_row}: ${output}")
                if (meta.id == other.id) throw new IllegalArgumentException("CSV row ${meta.csv_row}: duplicate analysis identity")
            }
        }
    }
}
