"""Independent synthetic reproduction of terminal-parent overlap disagreement.

No saved EMN001 sequences are used. Reference intervals are 0-based, half-open.
This checks existing production behavior, not a new correction mechanism.
"""

import random
import unittest

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def fixture(position=114, reverse_all=False):
    rng = random.Random(927461)
    reference = list(''.join(rng.choice('ACGT') for _ in range(160)))
    reference[109] = reference[114] = 'G'
    reference = ''.join(reference)
    altered = reference[:position] + 'A' + reference[position + 1:115]
    sequences = [reverse_complement(altered), reverse_complement(altered[33:111]),
        reverse_complement(altered[40:98]), reference[45:121],
        reverse_complement(reference[74:129]), reference[66:116]]
    if reverse_all:
        sequences = [reverse_complement(s) for s in sequences]
    reads = [Read(f'synthetic_{i}', s, (35,) * len(s)) for i, s in enumerate(sequences)]
    return reference, reads


def sequences(pool):
    return [record.current.sequence for record in pool.active_derived]


class TerminalParentOverlapTests(unittest.TestCase):
    @unittest.expectedFailure
    def test_existing_damage_route_recovers_supported_terminal_overlap(self):
        # Known unmet requirement. Equivalent-containment retirement recovers
        # this extension but fails the broader frozen coordinate-safety gate.
        # Keep the requirement visible; do not weaken it to accept fragmentation.
        for reverse_all in (False, True):
            with self.subTest(reverse_all=reverse_all):
                reference, reads = fixture(reverse_all=reverse_all)
                original = tuple(reads)
                graph = assemble_exact_unitigs(reads)
                pool, diagnostics = assemble(reads,
                    damage_profile=DamageProfile((.3,) * 5, (.3,) * 5))
                expected = min(reference[:129], reverse_complement(reference[:129]))
                self.assertGreater(diagnostics['candidate_classifications'].get('damage_compatible', 0), 0)
                self.assertLess(max(len(u.sequence) for u in graph.unitigs), 129)
                self.assertEqual(pool.raw_evidence, original)
                self.assertEqual(tuple(reads), original)
                self.assertIn(expected, sequences(pool))

    def test_two_molecule_ids_do_not_supply_independent_allele_support(self):
        reference, reads = fixture()
        pool, diagnostics = assemble(reads, molecule_ids=[0, 0, 0, 1, 1, 1],
            damage_profile=DamageProfile((.3,) * 5, (.3,) * 5))
        expected = min(reference[:129], reverse_complement(reference[:129]))
        self.assertNotIn(expected, sequences(pool))
        self.assertEqual(diagnostics['candidate_classifications'].get('damage_compatible', 0), 0)
        self.assertGreater(diagnostics['candidate_classifications'].get('insufficient_molecules', 0), 0)

    def test_internal_allele_is_not_reclassified_as_terminal_damage(self):
        for reverse_all in (False, True):
            with self.subTest(reverse_all=reverse_all):
                reference, reads = fixture(position=109, reverse_all=reverse_all)
                pool, diagnostics = assemble(reads,
                    damage_profile=DamageProfile((.3,) * 5, (.3,) * 5))
                expected = min(reference[:129], reverse_complement(reference[:129]))
                self.assertNotIn(expected, sequences(pool))
                self.assertEqual(diagnostics['candidate_classifications'].get('damage_compatible', 0), 0)
                self.assertGreater(diagnostics['candidate_classifications'].get('non_directional_or_internal', 0), 0)


if __name__ == '__main__':
    unittest.main()
