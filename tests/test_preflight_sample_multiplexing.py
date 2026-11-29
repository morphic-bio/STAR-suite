#!/usr/bin/env python3
"""Functional checks for the advisory sample-group diagnostic."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

SPEC = importlib.util.spec_from_file_location('sample_preflight', Path(__file__).resolve().parents[1] / 'scripts/preflight_sample_multiplexing.py')
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class SamplePreflightTest(unittest.TestCase):
    def check_reads(self, codes, configured=False):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'reads.fq'
            with p.open('w') as f:
                for i, code in enumerate(codes):
                    f.write(f'@r{i}\n{code}\n+\n' + 'I'*len(code) + '\n')
            return MODULE.assess(p, {'AAAA':'A', 'TTTT':'A', 'CCCC':'B'}, 4, 0, 10000, 1000, .50, .95, configured)

    def test_multiple_codes_in_one_sample_suppress_warning(self):
        r = self.check_reads(['AAAA']*490 + ['TTTT']*490 + ['CCCC']*20)
        self.assertEqual(r['classification'], 'single_sample_dominant')
        self.assertFalse(r['warning'])

    def test_mixture_warns_and_configuration_suppresses(self):
        codes = ['AAAA']*500 + ['CCCC']*500
        self.assertTrue(self.check_reads(codes)['warning'])
        r = self.check_reads(codes, configured=True)
        self.assertEqual(r['classification'], 'multiple_sample_groups')
        self.assertFalse(r['warning'])

    def test_fraction_boundary_and_short_read_denominator(self):
        self.assertTrue(self.check_reads(['AAAA']*250 + ['CCCC']*250 + ['N']*500)['warning'])
        r = self.check_reads(['AAAA']*250 + ['CCCC']*249 + ['N']*501)
        self.assertEqual(r['reads_sampled'], 1000)
        self.assertFalse(r['warning'])

    def test_single_sample_boundary(self):
        self.assertFalse(self.check_reads(['AAAA']*950 + ['CCCC']*50)['warning'])
        self.assertTrue(self.check_reads(['AAAA']*949 + ['CCCC']*51)['warning'])

    def test_tiny_input_and_conflicting_map(self):
        self.assertEqual(self.check_reads(['AAAA', 'CCCC'])['classification'], 'insufficient_reads')
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'map.tsv'
            p.write_text('sequence\tsample\nAAAA\tA\nAAAA\tB\n')
            with self.assertRaises(ValueError):
                MODULE.read_map(p)


if __name__ == '__main__':
    unittest.main()
