"""Small discriminative checks for the research-only local template decision."""

import unittest

from anvaya.local_templates import local_template_candidate
from anvaya.raw_consensus import DamageProfile, RawPlacement
from anvaya.reads import Read


def window(bases, position=0, *, reverse=False, qualities=None):
    reads = []
    placements = []
    for index, base in enumerate(bases):
        sequence = "G" * position + base + "G" * (7 - position)
        reads.append(Read(str(index), sequence,
                          tuple(qualities[index] if qualities else 35 for _ in sequence)))
        placements.append(RawPlacement(index, 0, reverse, 0, len(sequence)))
    return reads, tuple(placements)


class LocalTemplateTests(unittest.TestCase):
    def test_terminal_damage_is_corrected_with_independent_clean_support(self):
        reads, placements = window("CCCT")
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), ()),
        )
        self.assertEqual(calls[0].status, "called")
        self.assertEqual(calls[0].alleles, ("C",))
        self.assertEqual(normalized[3].sequence[0], "C")
        self.assertEqual(reads[3].sequence[0], "T")

    def test_low_depth_remains_unchanged(self):
        reads, placements = window("CT")
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), ()),
        )
        self.assertEqual(calls[0].status, "uncertain")
        self.assertEqual(normalized, reads)

    def test_supported_minority_variant_is_not_collapsed(self):
        reads, placements = window("CCCTT", position=3)
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), (.25,)),
        )
        self.assertEqual(calls[3].status, "split")
        self.assertEqual(set(calls[3].alleles), {"C", "T"})
        self.assertEqual(normalized, reads)

    def test_supported_terminal_alternative_is_not_called_damage(self):
        reads, placements = window("CCCTT")
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), ()),
        )
        self.assertEqual(calls[0].status, "split")
        self.assertEqual(normalized, reads)

    def test_singleton_high_quality_interior_variant_abstains(self):
        reads, placements = window("CCCT", position=3)
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), (.25,)),
        )
        self.assertEqual(calls[3].status, "uncertain")
        self.assertEqual(normalized, reads)

    def test_low_quality_interior_error_can_be_corrected(self):
        reads, placements = window("CCCT", position=3, qualities=(35, 35, 35, 10))
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), (.25,)),
        )
        self.assertEqual(calls[3].status, "called")
        self.assertEqual(normalized[3].sequence[3], "C")

    def test_reverse_strand_uses_raw_three_prime_damage(self):
        reads, placements = window("GGGA", position=7, reverse=True)
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((), (.25,)),
        )
        self.assertEqual(calls[0].status, "called")
        self.assertEqual(calls[0].alleles, ("C",))
        self.assertEqual(normalized[3].sequence[7], "G")

    def test_duplicate_molecule_does_not_create_independent_support(self):
        reads, placements = window("CCT")
        calls, normalized = local_template_candidate(
            reads, placements, DamageProfile((.25,), ()), [0, 0, 1],
        )
        self.assertEqual(calls[0].status, "uncertain")
        self.assertEqual(normalized, reads)

    def test_ambiguous_read_placement_is_rejected(self):
        reads, placements = window("CCCT")
        with self.assertRaisesRegex(ValueError, "one unambiguous"):
            local_template_candidate(
                reads, placements + (placements[3],), DamageProfile((.25,), ()),
            )


if __name__ == "__main__":
    unittest.main()
