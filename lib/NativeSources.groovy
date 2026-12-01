import java.security.MessageDigest

/** Hash source names and bytes independently of checkout path and mtime. */
class NativeSources {
    static String digest(File root, List<String> paths) {
        def files = []
        paths.each { name ->
            def src = new File(root, name)
            if (src.isDirectory()) {
                src.eachFileRecurse { f ->
                    if (f.isFile() && (f.name == 'Makefile' || f.name ==~ /.*\.(c|h|sh|py|mk)/)) files << f
                }
            } else files << src
        }
        def hash = MessageDigest.getInstance('SHA-256')
        files.sort { it.path }.each { f ->
            hash.update(root.toPath().relativize(f.toPath()).toString().getBytes('UTF-8'))
            hash.update((byte) 0)
            hash.update(MessageDigest.getInstance('SHA-256').digest(f.bytes))
        }
        return hash.digest().encodeHex().toString()
    }
}
