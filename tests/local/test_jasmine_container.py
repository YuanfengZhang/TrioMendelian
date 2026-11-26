"""Check active Jasmine runtime JVM and empty-input contracts."""

from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]


class JasmineContainerTests(unittest.TestCase):
    def test_active_image(self) -> None:
        config: str = (ROOT / 'conf/containers.config').read_text()
        self.assertIn("container = 'ghcr.io/sacgf/jasmine:sha-8d58486'", config)

    def test_empty_path_needs_no_python(self) -> None:
        runtime: str = (ROOT / 'modules/local/jasmine/merge/main.nf').read_text()
        self.assertNotIn('python', runtime)
        self.assertIn('cp ${empty}', runtime)

    def test_runtime_keeps_memory_options(self) -> None:
        runtime: str = (ROOT / 'modules/local/jasmine/merge/main.nf').read_text()
        self.assertIn('export JAVA_TOOL_OPTIONS="-Xmx${Math.max(1, task.memory.toGiga() - 1)}g', runtime)
        self.assertIn('-Djava.io.tmpdir=\\$PWD/.tmp', runtime)
        self.assertIn('if (task.memory < 2.GB)', runtime)
        self.assertIn('min_support=1 threads=1', runtime)
        self.assertIn('--output_genotypes', runtime)


if __name__ == '__main__':
    unittest.main()
