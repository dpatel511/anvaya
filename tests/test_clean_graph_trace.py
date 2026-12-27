"""Retain demonstrated failures; a better attribution is not a passing gate."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from clean_graph_trace import trace


class CleanGraphTraceTests(unittest.TestCase):
    def test_repeat_misjoin_is_not_a_missing_provenance_problem(self):
        result = trace(199001, 'repeat', 2)
        self.assertEqual(result['diagnostics']['missing_raw_reads'], 0)
        self.assertEqual(result['diagnostics']['ambiguous_raw_reads'], 0)
        self.assertEqual(result['frozen_gate']['lost_correct_coordinates'], 283)
        self.assertEqual(result['frozen_gate'], result['supplemental_comparison'])
        self.assertEqual([c['length'] for c in result['incompatible_contigs']], [652])
        self.assertTrue(all(t['mismatches'] > 0
            for t in result['incompatible_contigs'][0]['transforms']))

    def test_strain_branches_build_no_mosaics(self):
        # Until #101 the graph walked through branches and this case built six
        # mosaics (lost 513). Stopping at branches builds none.
        result = trace(199002, 'strains', 5)
        self.assertEqual(result['frozen_gate'], result['supplemental_comparison'])
        self.assertEqual(result['frozen_gate']['extra_mosaic_contigs'], 0)
        self.assertEqual(result['frozen_gate']['lost_correct_coordinates'], 0)
        self.assertEqual(result['frozen_gate']['new_incorrect_coordinates'], 0)
        self.assertFalse(result['provenance_disagreements'])
        self.assertFalse(result['incompatible_contigs'])


if __name__ == '__main__':
    unittest.main()
