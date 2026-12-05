"""Local 0-based phase projection preserves linked and unlinked evidence."""

import sys
import unittest
from pathlib import Path

from anvaya.overlap_progressive import ProgressiveSequencePool
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from local_linked_group_opportunity import _group_phase  # noqa: E402


class LocalLinkedGroupTests(unittest.TestCase):
    def test_two_independent_molecules_per_allele_pair_link(self):
        reference = "A" * 80
        alternate = reference[:20] + "C" + reference[21:60] + "G" + reference[61:]
        reads = [Read(str(index), sequence, (35,) * 80)
                 for index, sequence in enumerate((reference, reference,
                                                   alternate, alternate))]
        pool = ProgressiveSequencePool.from_reads(reads)
        phase = _group_phase(pool, tuple((index, 0, False)
                                         for index in range(4)),
                             DamageProfile((), ()))
        self.assertEqual(len(phase.links), 1)
        self.assertEqual({item[2] for item in phase.links[0].allele_pair_molecules},
                         {(0, 1), (2, 3)})

    def test_separate_marker_molecules_do_not_link(self):
        reference = "A" * 80
        left = reference[:20] + "C" + reference[21:]
        right = reference[:60] + "G" + reference[61:]
        reads = [Read(str(index), sequence, (35,) * len(sequence))
                 for index, sequence in enumerate((reference[:40],) * 2
                                                  + (left[:40],) * 2
                                                  + (reference[40:],) * 2
                                                  + (right[40:],) * 2)]
        pool = ProgressiveSequencePool.from_reads(reads)
        placements = tuple((index, 0 if index < 4 else 40, False)
                           for index in range(8))
        phase = _group_phase(pool, placements, DamageProfile((), ()))
        self.assertEqual(phase.variable_positions_0based, (20, 60))
        self.assertEqual(phase.links, ())


if __name__ == "__main__":
    unittest.main()
