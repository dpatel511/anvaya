"""Frozen containment regressions; reference intervals are 0-based, half-open."""
import sys
import unittest
from pathlib import Path

from anvaya.damage_string_graph import assemble
from anvaya.raw_consensus import DamageProfile, project_raw_consensus

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from controlled_assembly import score
from variable_length_validation import fixture


class ContainmentRecoveryTests(unittest.TestCase):
    def test_shared_minor_strain_evidence_remains_recoverable(self):
        self.check_recovery(199001, 'strains', 2, 0, 1, 2069, 2120)

    def test_repeat_copy_evidence_remains_recoverable(self):
        for damage in (0, .25):
            with self.subTest(damage=damage):
                self.check_recovery(199002, 'repeat', 5, damage, 0, 1599, 1635)

    def check_recovery(self, seed, panel, depth, damage, reference, start, stop):
        references, reads, origins, events, _ = fixture(
            seed, panel, damage, .002 if damage else 0, True, depth,
        )
        original = tuple(reads)
        rates = tuple(damage * .65 ** i for i in range(5))
        profile = DamageProfile(rates, rates)
        pool, _ = assemble(reads, damage_profile=profile)
        polished, _ = project_raw_consensus(pool, profile)
        self.assertEqual(pool.raw_evidence, original)
        self.assertEqual(tuple(reads), original)
        for stage, sequences in (('layout', None), ('consensus', polished)):
            with self.subTest(stage=stage):
                metrics = score(pool, references, origins, sequences,
                                damage_events=events, include_coordinate_states=True)
                states = {
                    (s['reference'], s['position_0based']): s['status']
                    for s in metrics['nonduplicated_accuracy_coordinate_states']
                }
                for position in range(start, stop):
                    self.assertEqual(states.get((reference, position)), 'concordant_correct')


if __name__ == '__main__':
    unittest.main()
