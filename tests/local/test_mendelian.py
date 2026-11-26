import sys
import importlib.util
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
spec = importlib.util.spec_from_file_location(
    'trio_utils', Path(__file__).parents[2] / 'bin/trio_utils.py'
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class InheritanceTests(unittest.TestCase):
    def test_consistent(self) -> None:
        self.assertEqual(
            module.basic_status('chr1', [(0, 1), (0, 0), (0, 1)], 'female')[0], 'consistent'
        )

    def test_violation(self) -> None:
        self.assertEqual(
            module.basic_status('1', [(0, 0), (0, 0), (0, 1)], 'female')[0], 'violation'
        )

    def test_multiallelic(self) -> None:
        self.assertEqual(
            module.basic_status('chr2', [(0, 2), (0, 1), (1, 2)], 'female')[0], 'consistent'
        )

    def test_partial_missing(self) -> None:
        self.assertEqual(
            module.basic_status('chr1', [(0, None), (0, 0), (0, 1)], 'female')[0], 'not_evaluable'
        )

    def test_haploid(self) -> None:
        self.assertEqual(
            module.basic_status('chr1', [(1,), (0, 0), (0, 1)], 'male')[0], 'unsupported'
        )

    def test_sex_chromosome(self) -> None:
        self.assertEqual(
            module.basic_status('chrX', [(0, 1), (0,), (0, 1)], 'female')[0], 'unsupported'
        )

    def test_noncanonical(self) -> None:
        self.assertEqual(
            module.basic_status('chrMT', [(1,), (1,), (1,)], 'unknown')[0], 'unsupported'
        )


if __name__ == '__main__':
    unittest.main()
