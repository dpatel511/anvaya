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

    def test_gate_counts_previously_missed_strain_mosaics(self):
        # On 2026-09-26 the frozen view missed these six mosaics (lost 3,
        # discordant 1, incorrect 5, mosaics 0). Since the 2026-10-02 ancestry
        # accounting repair, score() always uses complete evaluation ancestry,
        # so the gate itself now counts them and both views agree.
        result = trace(199002, 'strains', 5)
        self.assertEqual(result['frozen_gate'], result['supplemental_comparison'])
        self.assertEqual(result['frozen_gate']['extra_mosaic_contigs'], 6)
        self.assertEqual(result['frozen_gate']['lost_correct_coordinates'], 513)
        self.assertEqual(result['frozen_gate']['new_incorrect_coordinates'], 0)
        self.assertFalse(result['provenance_disagreements'])


if __name__ == '__main__':
    unittest.main()
