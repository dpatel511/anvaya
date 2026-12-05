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

    def test_complete_provenance_exposes_previously_missed_mosaics(self):
        result = trace(199002, 'strains', 5)
        self.assertEqual(result['frozen_gate']['extra_mosaic_contigs'], 0)
        self.assertEqual(result['supplemental_comparison']['extra_mosaic_contigs'], 6)
        self.assertEqual(result['frozen_gate']['new_incorrect_coordinates'], 5)
        self.assertGreater(result['supplemental_comparison']['lost_correct_coordinates'], 0)
        self.assertTrue(result['provenance_disagreements'])


if __name__ == '__main__':
    unittest.main()
