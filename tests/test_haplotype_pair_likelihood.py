"""Small synthetic checks for damage-aware overlap likelihood geometry."""

import sys
import unittest
from pathlib import Path

from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from haplotype_pair_likelihood import score_pair  # noqa: E402


SEQUENCE = "ACGTTGCAACGATCGTACGATGCTAGCTAGCATCGATCGTACGATCGATCGTAGCTAGCTACGATCGTACGA"


class PairLikelihoodTests(unittest.TestCase):
    def test_identical_short_reads_are_not_overcalled(self):
        read = Read("one", SEQUENCE, (35,) * len(SEQUENCE))
        evidence = score_pair(read, read, 0, False, DamageProfile((), ()))
        self.assertEqual(evidence.decision, "unclassified")
        self.assertLess(evidence.log_different_over_same, 0)

    def test_internal_high_quality_variant_increases_different_evidence(self):
        first = Read("first", SEQUENCE, (35,) * len(SEQUENCE))
        other = SEQUENCE[:35] + ("A" if SEQUENCE[35] != "A" else "C") + SEQUENCE[36:]
        second = Read("second", other, (35,) * len(other))
        identical = score_pair(first, first, 0, False, DamageProfile((), ()))
        variant = score_pair(first, second, 0, False, DamageProfile((), ()))
        self.assertGreater(variant.log_different_over_same,
                           identical.log_different_over_same)
        self.assertEqual(variant.decision, "unclassified")

    def test_terminal_damage_is_less_decisive_than_true_variant(self):
        source = "C" + SEQUENCE[1:]
        first = Read("first", source, (35,) * len(source))
        second = Read("second", "T" + source[1:], (35,) * len(source))
        damaged = score_pair(first, second, 0, False, DamageProfile((.25,), ()))
        no_damage = score_pair(first, second, 0, False, DamageProfile((), ()))
        self.assertLess(damaged.log_different_over_same,
                        no_damage.log_different_over_same)

    def test_reverse_complement_and_offset(self):
        first = Read("first", SEQUENCE[:60], (35,) * 60)
        second = Read("second", reverse_complement(SEQUENCE[20:]),
                      (35,) * (len(SEQUENCE) - 20))
        result = score_pair(first, second, 20, True, DamageProfile((), ()))
        self.assertEqual(result.overlap, 40)
        self.assertNotEqual(result.decision, "different")


if __name__ == "__main__":
    unittest.main()
