"""Evaluation ancestry is independent of consensus voting eligibility.

Synthetic origins and reference positions are 0-based, half-open. This does not
make alternative placements eligible for consensus or certify their true origin.
"""
import sys
import unittest
from dataclasses import replace
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from controlled_assembly import score
from quality_pre_layout import correct
from variable_length_validation import fixture


class EvaluationProvenanceTests(unittest.TestCase):
    def test_removing_consensus_votes_does_not_remove_evaluation_ancestry(self):
        reads = [Read('stem', 'AAAACGTC'), Read('a', 'CGTCGGAA'), Read('b', 'CGTCATAT')]
        refs = ['AAAACGTCGGAA', 'AAAACGTCATAT']
        origins = [(0, 0, 8, False), (0, 4, 12, False), (1, 4, 12, False)]
        pool, _ = evidence_pool(reads, assemble_exact_unitigs(reads, minimum_overlap=4))
        withheld = replace(pool, derived=tuple(replace(r, raw_placements=()) for r in pool.derived))
        before = score(pool, refs, origins, include_coordinate_states=True)
        after = score(withheld, refs, origins, include_coordinate_states=True)
        self.assertEqual(after, before)
        self.assertTrue(all(not r.raw_placements for r in withheld.derived))

    def test_frozen_damage_conflict_was_present_before_quality_correction(self):
        refs, reads, origins, events, _ = fixture(199001, 'unique', .25, .002, True, 5)
        rates = tuple(.25 * .65 ** i for i in range(5))
        corrected, _ = correct(reads, DamageProfile(rates, rates))
        for topology_reads in (reads, corrected):
            pool, _ = evidence_pool(reads, assemble_exact_unitigs(topology_reads))
            metrics = score(pool, refs, origins, damage_events=events, include_coordinate_states=True)
            states = {s['position_0based']: s['status']
                      for s in metrics['nonduplicated_accuracy_coordinate_states']}
            self.assertEqual(states[1702], 'discordant')
        # The original raw observations are still present after topology repair.
        self.assertEqual(reads[76], corrected[76])

    def test_mismatched_ancestry_membership_is_rejected(self):
        reads = [Read('read', 'ACGT')]
        pool, _ = evidence_pool(reads, assemble_exact_unitigs(reads, minimum_overlap=2))
        invalid = replace(pool, provenance_placements=((), ()))
        with self.assertRaisesRegex(ValueError, 'ancestry membership'):
            score(invalid, ['ACGT'], [(0, 0, 4, False)])


if __name__ == '__main__':
    unittest.main()
