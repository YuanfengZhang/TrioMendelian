"""Keep project identity consistent across public interfaces."""

from pathlib import Path
import json
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]


class ProjectIdentityTests(unittest.TestCase):
    def test_workflow_entrypoint(self) -> None:
        entry: str = (ROOT / 'main.nf').read_text()
        self.assertIn("include { TRIOMENDELIAN } from './workflows/triomendelian'", entry)
        self.assertIn('workflow TRIOMENDELIAN {', (ROOT / 'workflows/triomendelian.nf').read_text())
        self.assertFalse((ROOT / 'workflows/trioanalysis.nf').exists())

    def test_public_metadata(self) -> None:
        self.assertIn("name            = 'TrioMendelian'", (ROOT / 'nextflow.config').read_text())
        self.assertEqual(json.loads((ROOT / 'modules.json').read_text())['name'], 'TrioMendelian')
        self.assertEqual(json.loads((ROOT / 'nextflow_schema.json').read_text())['title'], 'TrioMendelian parameters')
        self.assertTrue((ROOT / 'README.md').read_text().startswith('# TrioMendelian\n'))

    def test_diagram_identity(self) -> None:
        source: str = (ROOT / 'assets/metro_map.mmd').read_text()
        self.assertIn('%%metro title: TrioMendelian', source)
        self.assertNotIn('TRIOANALYSIS:', source)
        for suffix in ['animated.svg', 'light.png', 'dark.png']:
            self.assertTrue((ROOT / f'docs/images/triomendelian_metro_map_{suffix}').is_file())
        svg: str = (ROOT / 'docs/images/triomendelian_metro_map_animated.svg').read_text()
        self.assertIn('TrioMendelian', svg)
        self.assertNotIn('TRIOANALYSIS:', svg)

    def test_report_and_runtime_identity(self) -> None:
        self.assertIn('# TrioMendelian', (ROOT / 'bin/summarize.py').read_text())
        self.assertIn("'triomendelian:local'", (ROOT / 'modules/local/run_info/main.nf').read_text())
        self.assertNotIn('trioanalysis-xy-tools', (ROOT / 'modules/local/run_info/main.nf').read_text())


if __name__ == '__main__':
    unittest.main()
