/** Per-test CSV fixtures; paths remain local and independent across tests. */
class BatchFixtures {
    static String sheet(Object output, Object project, String scenario) {
        File root = new File(output.toString())
        root.mkdirs()
        String source = project.toString() + '/tests/data/'
        List header = ['child', 'mother', 'father', 'child_gender', 'type', 'outdir']
        List row = [source + 'child.vcf', source + 'mother.vcf', source + 'father.vcf', 'female', 'sm', new File(root, 'row-a').path]
        List rows = [row]
        switch (scenario) {
            case 'empty': rows = []; break
            case 'missing-header': header.removeLast(); break
            case 'duplicate-header': header[5] = 'child'; break
            case 'unknown-header': header[5] = 'output'; break
            case 'blank': row[1] = ''; break
            case 'bad-type': row[4] = 'SM'; break
            case 'bad-sex': row[3] = 'Female'; break
            case 'missing-file': row[0] = source + 'absent.vcf'; break
            case 'nested-output': rows.add(row.take(5) + [new File(root, 'row-a/nested').path]); break
            case 'symlink-output':
                File target = new File(root, 'row-a')
                target.mkdirs()
                File alias = new File(root, 'row-alias')
                if (!alias.exists()) java.nio.file.Files.createSymbolicLink(alias.toPath(), target.toPath())
                rows.add(row.take(5) + [alias.path])
                break
            case 'equal-basenames':
                File second = new File(root, 'second-family')
                second.mkdirs()
                List paths = ['child','mother','father'].collect { role ->
                    File copy = new File(second, role + '.vcf')
                    String content = new File(source + role + '.vcf').text
                    if (role == 'child') content = content.replace('GT\t0/1', 'GT\t1/1')
                    copy.text = content
                    copy.path
                }
                rows.add(paths + ['male', 'sm', new File(root, 'row-b').path])
                break
            case 'report-output': row[5] = new File(root, 'reports/pipeline_info').path; break
            case 'source-output': row[5] = source; break
            case 'last-bad-row': rows.add(row.take(3) + ['female', 'broken', new File(root, 'row-b').path]); break
            case 'last-multisample': rows.add([source + 'modules/sm/merged.vcf.gz', row[1], row[2], 'male', 'sm', new File(root, 'row-b').path]); break
            case 'mixed':
                rows.add(row.take(3) + ['male', 'sm', new File(root, 'row-b').path])
                rows.add(['child','mother','father'].collect { source + it + '.sv.vcf' } + ['female','sv',new File(root, 'row-c').path])
                break
            case 'quoted':
                File quoted = new File(root, "inputs with spaces, comma \"quoted\" and apostrophe's")
                quoted.mkdirs()
                ['child','mother','father'].eachWithIndex { role, i ->
                    File copy = new File(quoted, role + '.vcf')
                    copy.bytes = new File(source + role + '.vcf').bytes
                    row[i] = copy.path
                }
                break
        }
        def encode = { value -> '"' + value.toString().replace('"', '""') + '"' }
        String text = ([header] + rows).collect { values -> values.collect(encode).join(',') }.join('\r\n') + '\r\n'
        if (scenario == 'quoted') text = '﻿' + text
        if (scenario == 'malformed') text += '"unterminated'
        File sheet = new File(root, 'samples.csv')
        sheet.setText(text, 'UTF-8')
        sheet.path
    }
}
