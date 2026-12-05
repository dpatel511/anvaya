"""Synthetic truth-blind read-neighborhood checks; no reference in caller."""

import random
import unittest

from anvaya.local_overlap_templates import normalize_from_overlap_neighborhoods
from anvaya.overlap_assembly import _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


TEMPLATE = "CGATGCTAGTCGATACGTTCAGTACGATCGTACGATGCTA"


class LocalOverlapTemplateTests(unittest.TestCase):
    def test_indexed_neighborhoods_match_small_exhaustive_oracle(self):
        rng = random.Random(73103)
        reference = "".join(rng.choice("ACGT") for _ in range(180))
        reads = []
        for index in range(14):
            start = rng.randrange(130)
            sequence = reference[start:start + 50]
            if rng.randrange(2):
                sequence = reverse_complement(sequence)
            reads.append(Read(str(index), sequence, (35,) * 50))
        anchors = _anchor_index(reads, 15, 0, 8, 100)
        for seed_index, seed in enumerate(reads):
            indexed = _candidate_alignments(
                seed.sequence, reads, list(range(len(reads))), anchors,
                {seed_index}, anchor_k=15, anchors_per_read=8,
                maximum_anchor_occurrences=100, minimum_anchor_matches=1,
                minimum_overlap=30, minimum_identity=.9,
                minimum_ry_identity=.99, position_bits=(50).bit_length(),
                target_window=50,
            )
            observed = {(item.read_index, item.reverse, item.offset)
                        for item in indexed}
            expected = set()
            for member_index, member in enumerate(reads):
                if member_index == seed_index:
                    continue
                for reverse in (False, True):
                    sequence = (reverse_complement(member.sequence) if reverse
                                else member.sequence)
                    for offset in range(-20, 21):
                        start, stop = max(0, offset), min(50, offset + 50)
                        if seed.sequence[start:stop] == sequence[start - offset:stop - offset]:
                            expected.add((member_index, reverse, offset))
            self.assertEqual(observed, expected)

    def test_terminal_damage_corrects_from_other_molecules(self):
        reads = [Read(str(index), TEMPLATE, (35,) * len(TEMPLATE))
                 for index in range(3)]
        reads.append(Read("damaged", "T" + TEMPLATE[1:], (35,) * len(TEMPLATE)))
        corrected, diagnostics = normalize_from_overlap_neighborhoods(
            reads, DamageProfile((.25,), ()),
        )
        self.assertEqual(corrected[3].sequence, TEMPLATE)
        self.assertEqual(diagnostics["changed_bases"], 1)
        self.assertEqual(reads[3].sequence[0], "T")

    def test_supported_interior_variant_is_preserved(self):
        variant = TEMPLATE[:20] + "C" + TEMPLATE[21:]
        self.assertNotEqual(variant, TEMPLATE)
        reads = [Read(str(index), sequence, (35,) * len(TEMPLATE))
                 for index, sequence in enumerate((TEMPLATE, TEMPLATE, TEMPLATE,
                                                    variant, variant))]
        corrected, diagnostics = normalize_from_overlap_neighborhoods(
            reads, DamageProfile((.25,), ()),
        )
        self.assertEqual(corrected, reads)
        self.assertEqual(diagnostics["changed_bases"], 0)

    def test_reverse_complement_damage_uses_raw_end(self):
        reads = [Read(str(index), reverse_complement(TEMPLATE), (35,) * len(TEMPLATE))
                 for index in range(3)]
        reads.append(Read("damaged", "T" + reads[0].sequence[1:],
                          (35,) * len(TEMPLATE)))
        corrected, _ = normalize_from_overlap_neighborhoods(
            reads, DamageProfile((.25,), ()),
        )
        self.assertEqual(corrected[3].sequence, reads[0].sequence)

    def test_duplicate_molecules_do_not_create_support(self):
        reads = [Read(str(index), TEMPLATE, (35,) * len(TEMPLATE))
                 for index in range(2)]
        reads.append(Read("damaged", "T" + TEMPLATE[1:], (35,) * len(TEMPLATE)))
        corrected, _ = normalize_from_overlap_neighborhoods(
            reads, DamageProfile((.25,), ()), [0, 0, 1],
        )
        self.assertEqual(corrected, reads)


if __name__ == "__main__":
    unittest.main()
