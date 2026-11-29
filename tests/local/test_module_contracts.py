"""Validate module packaging and workflow boundaries without launching tools."""

from pathlib import Path
import re
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[2]


class ModuleContractTests(unittest.TestCase):
    def test_one_process_per_module(self) -> None:
        modules = list((ROOT / 'modules/local').rglob('main.nf'))
        self.assertEqual(len(modules), 21)
        for module in modules:
            with self.subTest(module=module):
                self.assertEqual(len(re.findall(r'^process \w+ \{', module.read_text(), re.M)), 1)
                self.assertTrue(module.with_name('meta.yml').is_file())

    def test_scientific_modules_do_not_capture_all_parameters(self) -> None:
        # Passing the full params map makes unrelated input-sheet edits invalidate task caches.
        for module in (ROOT / 'modules/local').rglob('main.nf'):
            if module.parent.name == 'run_info':
                continue
            with self.subTest(module=module):
                self.assertNotRegex(module.read_text(), r'\(params\s*[,)]')

    def test_metadata_matches_named_outputs(self) -> None:
        for module in (ROOT / 'modules/local').rglob('main.nf'):
            with self.subTest(module=module):
                metadata = yaml.safe_load(module.with_name('meta.yml').read_text())
                outputs = set(re.findall(r'emit: (\w+)', module.read_text()))
                self.assertEqual(outputs, set(metadata['output']))
                self.assertTrue(metadata['input'])

    def test_declared_environments_exist(self) -> None:
        for module in (ROOT / 'modules/local').rglob('main.nf'):
            if 'conda ' in module.read_text():
                environment = yaml.safe_load(module.with_name('environment.yml').read_text())
                self.assertTrue(environment['dependencies'])
                self.assertTrue(
                    all('=' in dependency for dependency in environment['dependencies'])
                )

    def test_orchestration_contains_no_process_definitions(self) -> None:
        for folder in ('workflows', 'subworkflows'):
            for script in (ROOT / folder).rglob('*.nf'):
                self.assertNotRegex(script.read_text(), r'(?m)^process ')

    def test_rename_input_staging_is_distinct(self) -> None:
        text = (ROOT / 'modules/local/rename_sample/main.nf').read_text()
        self.assertIn("stageAs: 'source.vcf.gz'", text)
        self.assertIn("stageAs: 'source.vcf.gz.tbi'", text)

    def test_sm_tools_are_independent(self) -> None:
        text = (ROOT / 'subworkflows/local/sm_mendelian/main.nf').read_text()
        self.assertIn('VBT_MENDEL(trios, reference, parBeds)', text)
        self.assertNotIn(
            'VBT_MENDEL.out', text.split('RTG_MENDEL(joined', 1)[1].split('\n', 1)[0]
        )


if __name__ == '__main__':
    unittest.main()
