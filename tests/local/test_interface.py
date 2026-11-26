"""Keep declared CLI arguments aligned with the local module interfaces."""

from pathlib import Path
import json
import re
import unittest

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]


class InterfaceTests(unittest.TestCase):
    def test_mafft_default_enum_and_provenance(self) -> None:
        schema: dict = json.loads((ROOT / 'nextflow_schema.json').read_text())
        self.assertEqual(schema['properties']['phab-align']['default'], 'mafft')
        self.assertEqual(schema['properties']['phab-align']['enum'], ['mafft', 'poa', 'wfa'])
        self.assertRegex((ROOT / 'nextflow.config').read_text(), r"phab_align\s*=.*: 'mafft'")
        self.assertRegex((ROOT / 'main.nf').read_text(), r"'phab-align'\s*:\s*'phab_align'")
        module: str = (ROOT / 'modules/local/truvari/phab/main.nf').read_text()
        self.assertIn('--align ${align}', module)
        self.assertIn('alignment_backend: ${align}', module)
        self.assertIn('mafft --version', module)
        self.assertIn(
            'effective_phab_align: phabAlign', (ROOT / 'modules/local/run_info/main.nf').read_text()
        )
        environment: dict = yaml.safe_load(
            (ROOT / 'modules/local/truvari/phab/environment.yml').read_text()
        )
        self.assertIn('mafft=7.526', environment['dependencies'])

    def test_named_args_are_declared_and_mapped(self) -> None:
        config: str = (ROOT / 'nextflow.config').read_text()
        selectors: str = (ROOT / 'conf/modules.config').read_text()
        schema: dict = json.loads((ROOT / 'nextflow_schema.json').read_text())
        names: set[str] = set(re.findall(r'params\.(\w+_args|\w+_plugin_args)', selectors))
        self.assertEqual(len(names), 16)
        for name in names:
            self.assertRegex(config, rf"\b{name}\s*=.*: ''")
            self.assertEqual(schema['properties'][name.replace('_', '-')]['default'], '')
        self.assertRegex(selectors, r'ext.args_norm\s*=.*params.prepare_norm_args')
        self.assertRegex(selectors, r'ext.args_sort\s*=.*params.prepare_sort_args')
        self.assertRegex(selectors, r'ext.args_plugin\s*=.*params.bcftools_mendelian_plugin_args')

    def test_version_probes_do_not_receive_extra_args(self) -> None:
        for module in (ROOT / 'modules/local').rglob('main.nf'):
            for line in module.read_text().splitlines():
                if line.strip().startswith('detected='):
                    self.assertNotIn('${args}', line, str(module))

    def test_multi_command_slots_and_fixed_invariants(self) -> None:
        sample: str = (ROOT / 'modules/local/prepare_sample/main.nf').read_text()
        sample_flat: str = re.sub(r'\\+\n\s*', '', sample)
        self.assertIn('bcftools view ${args} -s', sample_flat)
        self.assertIn('bcftools norm ${args_norm} -c e', sample_flat)
        self.assertIn('bcftools sort ${args_sort} -T', sample_flat)
        self.assertNotIn('bcftools view ${args} -T keep.bed', sample)
        merge: str = (ROOT / 'modules/local/merge_sm/main.nf').read_text()
        merge_flat: str = re.sub(r'\\+\n\s*', '', merge)
        self.assertIn('bcftools merge ${args} mother.vcf.gz father.vcf.gz child.vcf.gz', merge_flat)
        jasmine: str = (ROOT / 'modules/local/jasmine/merge/main.nf').read_text()
        self.assertIn('threads=1 --output_genotypes', re.sub(r'\\+\n\s*', '', jasmine))
        self.assertIn("'threads'", jasmine)
        self.assertIn("'default_zero_genotype'", jasmine)
        self.assertIn("'--lenient'", (ROOT / 'modules/local/rtg/mendelian/main.nf').read_text())
        survivor: str = (ROOT / 'modules/local/survivor/merge/main.nf').read_text()
        self.assertIn('accepts positional parameters', survivor)
        self.assertIn("${(params.svDistance != null ? params.svDistance : params.sv_distance)} 1 1 0 0 ${(params.svMinSize != null ? params.svMinSize : params.sv_min_size)}", survivor)
        plugin: str = (ROOT / 'modules/local/bcftools/mendelian2/main.nf').read_text()
        self.assertIn('-m a ${args_plugin}', plugin)
        self.assertIn('-m c ${args_plugin}', plugin)
        self.assertIn("'--rules-file'", plugin)
        self.assertNotIn(' -- -P', plugin)

    def test_java_memory_floor_and_per_task_caps(self) -> None:
        main: str = (ROOT / 'main.nf').read_text()
        self.assertIn("row.type == 'sm' && tools.contains('rtgtools')", main)
        self.assertIn("row.type == 'sv' && mergers.contains('jasmine')", main)
        self.assertIn('MemoryUnit.of(params.max_memory.toString()) < 2.GB', main)
        for name in ('rtg/format', 'rtg/mendelian', 'jasmine/merge'):
            module: str = (ROOT / 'modules/local' / name / 'main.nf').read_text()
            self.assertRegex(module, r'if \(task\.memory < 2\.GB\)\s*(?:\{\s*)?error\s')
            self.assertIn('Math.max(1, task.memory.toGiga() - 1)', module)
        schema: dict = json.loads((ROOT / 'nextflow_schema.json').read_text())
        self.assertIn('per-task', schema['properties']['max-cpus']['description'])
        self.assertIn('Shared local-executor', schema['properties']['max-cpus']['description'])
        self.assertEqual(schema['properties']['max-cpus']['default'], 14)
        self.assertEqual(schema['properties']['max-memory']['default'], '55410065408 B')


if __name__ == '__main__':
    unittest.main()
