"""Candidate controls, all genomic positions 0-based."""
import random
import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from quality_pre_layout import correct


class QualityPreLayoutTests(unittest.TestCase):
    def fixture(self):
        rng = random.Random(2026100102)
        reference = ''.join(rng.choices('ACGT', k=160))
        reads = [Read(str(i), reference[a:b], (35,) * (b-a))
                 for i, (a, b) in enumerate(((0, 100), (10, 110), (20, 120), (30, 130)))]
        target = reads[0]
        base = 'ACGT'[('ACGT'.index(target.sequence[60]) + 1) % 4]
        reads[0] = Read('0', target.sequence[:60] + base + target.sequence[61:],
                        (35,) * 60 + (10,) + (35,) * 39)
        return reference, reads

    def test_corrects_supported_error_and_preserves_raw_evidence(self):
        reference, reads = self.fixture()
        snapshot = tuple(reads)
        derived, audit = correct(reads, DamageProfile((), ()))
        self.assertEqual(derived[0].sequence, reference[:100])
        self.assertEqual(audit['counts']['changed_sites'], 1)
        self.assertEqual(tuple(reads), snapshot)
        self.assertEqual(derived[0].qualities, reads[0].qualities)
        pool, placements = evidence_pool(reads, assemble_exact_unitigs(derived))
        self.assertEqual(tuple(r.raw for r in pool.records), snapshot)
        self.assertEqual(placements['missing_raw_reads'], 0)
        self.assertEqual(max(len(r.current.sequence) for r in pool.derived), 130)
        self.assertLess(max(len(u.sequence) for u in assemble_exact_unitigs(reads).unitigs), 130)

    def test_reverse_geometry_and_input_order(self):
        _, reads = self.fixture()
        expected, _ = correct(reads, DamageProfile((), ()))
        reversed_reads = [Read(r.name, reverse_complement(r.sequence), tuple(reversed(r.qualities)))
                          for r in reversed(reads)]
        derived, audit = correct(reversed_reads, DamageProfile((), ()))
        self.assertEqual(audit['counts']['changed_sites'], 1)
        self.assertEqual({r.name: reverse_complement(r.sequence) for r in derived},
                         {r.name: r.sequence for r in expected})
        mixed = [Read(r.name, reverse_complement(r.sequence), tuple(reversed(r.qualities)))
                 if i % 2 else r for i, r in enumerate(reads)]
        derived, audit = correct(mixed, DamageProfile((), ()))
        self.assertEqual(audit['counts']['changed_sites'], 1)
        self.assertEqual(derived[0].sequence, expected[0].sequence)

    def test_high_quality_variant_and_terminal_damage_are_unchanged(self):
        reference, reads = self.fixture()
        reads[0] = Read('0', reads[0].sequence, (35,) * 100)
        self.assertEqual(correct(reads, DamageProfile((.25,) * 5, (.25,) * 5))[0], reads)
        self.assertEqual(reference[0], 'C')
        terminal = Read('terminal', 'T' + reference[1:100], (10,) + (35,) * 99)
        inputs = [terminal, *[Read(str(n), reference[:n], (35,) * n) for n in (90, 95, 110)]]
        self.assertEqual(correct(inputs, DamageProfile((.25,) * 5, (.25,) * 5))[0], inputs)

    def test_guard_follows_damage_rate_not_profile_length(self):
        reference, reads = self.fixture()
        # 150 rows, as in the M1 profiles: high at the ends, low inside.
        rates = tuple(.35 * .8 ** i + .002 for i in range(150))
        derived, audit = correct(reads, DamageProfile(rates, rates))
        self.assertEqual(derived[0].sequence, reference[:100])
        self.assertEqual(audit['counts']['changed_sites'], 1)
        # The same error under a rate at the threshold stays guarded.
        flat = DamageProfile((.1,) * 150, (.1,) * 150)
        self.assertEqual(correct(reads, flat)[0], reads)

    def test_conflicting_donor_alleles_and_duplicate_donors_abstain(self):
        reference, reads = self.fixture()
        # Donor at reference position 60 supports the target allele instead.
        donor = reads[3]
        reads[3] = Read('3', donor.sequence[:30] + reads[0].sequence[60] + donor.sequence[31:], donor.qualities)
        self.assertEqual(correct(reads, DamageProfile((), ()))[0], reads)
        _, reads = self.fixture()
        inputs = [reads[0], reads[1], Read('copy', reads[1].sequence, reads[1].qualities), reads[2]]
        self.assertEqual(correct(inputs, DamageProfile((), ()))[0], inputs)


if __name__ == '__main__':
    unittest.main()
