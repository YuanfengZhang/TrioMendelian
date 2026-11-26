from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]


class ResourceContractTests(unittest.TestCase):
    def test_no_task_wall_timeout(self) -> None:
        text = (ROOT / 'conf/base.config').read_text()
        self.assertNotIn('time =', text)
        self.assertIn('resourceLimits', text)

    def test_versions_pinned(self) -> None:
        text = (ROOT / 'conf/containers.config').read_text()
        self.assertNotIn(':latest', text)

    def test_bcftools_uses_default_happy_image(self) -> None:
        text = (ROOT / 'conf/containers.config').read_text()
        self.assertIn("container = 'ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha'", text)
        self.assertNotIn('bcftools_htslib', text)
        self.assertNotIn("withName: 'BCF_MENDEL'", text)
        self.assertNotIn('bcftools_htslib', (ROOT / 'scripts/test_images.sh').read_text())

    def test_no_missing_to_ref(self) -> None:
        text = '\n'.join(path.read_text() for path in (ROOT / 'modules').rglob('main.nf'))
        commands: str = '\n'.join(
            line for line in text.splitlines() if line.lstrip().startswith('bcftools merge ')
        )
        self.assertNotIn('--missing-to-ref', commands)

    def test_no_remote_config(self) -> None:
        text = (ROOT / 'nextflow.config').read_text()
        self.assertNotIn('https://', text)

    def test_no_project_tmp_in_system_tmp(self) -> None:
        for path in (ROOT / 'bin').glob('*.py'):
            self.assertNotIn("dir='/tmp'", path.read_text())


if __name__ == '__main__':
    unittest.main()
