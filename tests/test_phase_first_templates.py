"""Discriminative phase-before-correction fixtures; no reference in candidate."""

import random
import sys
import unittest
from pathlib import Path

from anvaya.overlap_progressive import ProgressiveSequencePool
from anvaya.raw_consensus import DamageProfile, RawPlacement
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from phase_first_templates import normalize, seed_group
from phase_first_validation import compare


RNG = random.Random(926101)
TEMPLATE = 'C' + ''.join(RNG.choice('ACGT') for _ in range(99))
PROFILE = DamageProfile((.25,) * 5, (.25,) * 5)


def read(sequence, index=0):
    return Read(str(index), sequence, (35,) * len(sequence))


def variant(sequence):
    values = list(sequence)
    for position in (20, 70):
        values[position] = next(b for b in 'ACGT' if (b in 'AG') != (values[position] in 'AG'))
    return ''.join(values)


class PhaseFirstTests(unittest.TestCase):
    def test_single_template_damage_corrects_without_mutating_raw(self):
        reads = [read(TEMPLATE, i) for i in range(3)] + [read('T' + TEMPLATE[1:], 3)]
        normalized, diagnostics = normalize(reads, PROFILE)
        self.assertEqual(normalized[3].sequence, TEMPLATE)
        self.assertEqual(reads[3].sequence[0], 'T')
        self.assertEqual(diagnostics['changed_bases'], 1)

    def test_transversion_markers_survive_discovery_and_partition(self):
        alternate = variant(TEMPLATE)
        reads = [read(TEMPLATE, i) for i in range(3)]
        reads += [read(alternate, i + 3) for i in range(3)]
        reads += [read('T' + alternate[1:], 6)]
        normalized, diagnostics = normalize(reads, PROFILE)
        self.assertGreater(diagnostics['markers'], 0)
        self.assertGreater(diagnostics['links'], 0)
        self.assertGreater(diagnostics['partitioned'], 0)
        self.assertEqual([r.sequence for r in normalized],
                         [TEMPLATE] * 3 + [alternate] * 4)
        conflicts = set()
        observed, observed_diagnostics = normalize(reads, PROFILE, incompatible_pairs=conflicts)
        self.assertEqual((observed, observed_diagnostics), (normalized, diagnostics))
        self.assertEqual(conflicts, {(a, b) for a in range(3) for b in range(3, 7)})

    def test_conserved_seed_cannot_join_supported_haplotypes(self):
        reads = [read(TEMPLATE[30:60])] + [read(TEMPLATE, i) for i in range(2)]
        reads += [read(variant(TEMPLATE), i + 3) for i in range(2)]
        placements = (RawPlacement(0, 30, False, 0, 30),) + tuple(
            RawPlacement(i, 0, False, 0, 100) for i in range(1, 5))
        conflicts = set()
        selected, diagnostics = seed_group(ProgressiveSequencePool.from_reads(reads), placements, PROFILE, conflicts)
        self.assertEqual(selected, (0,))
        self.assertEqual(diagnostics['unassigned_seed'], 1)
        self.assertEqual(conflicts, {(1, 3), (1, 4), (2, 3), (2, 4)})

    def test_unlinked_marker_blocks_abstain(self):
        alternate = variant(TEMPLATE)
        reads = [read(TEMPLATE[30:60])]
        placements = [RawPlacement(0, 30, False, 0, 30)]
        for start, stop in ((0, 45), (55, 100)):
            for sequence in (TEMPLATE, TEMPLATE, alternate, alternate):
                index = len(reads)
                reads.append(read(sequence[start:stop], index))
                placements.append(RawPlacement(index, start, False, 0, stop - start))
        conflicts = set()
        selected, diagnostics = seed_group(ProgressiveSequencePool.from_reads(reads), placements, PROFILE, conflicts)
        self.assertEqual(selected, (0,))
        self.assertEqual(diagnostics['markers'], 2)
        self.assertEqual(diagnostics['unlinked_or_ambiguous'], 1)
        self.assertEqual(conflicts, set())

    def test_reverse_complement_preserves_raw_end_geometry(self):
        reads = [read(TEMPLATE, i) for i in range(3)] + [read('T' + TEMPLATE[1:], 3)]
        reverse = [read(reverse_complement(r.sequence), i) for i, r in enumerate(reads)]
        forward, _ = normalize(reads, PROFILE)
        backward, _ = normalize(reverse, PROFILE)
        self.assertEqual([r.sequence for r in backward],
                         [reverse_complement(r.sequence) for r in forward])

    def test_low_depth_and_duplicate_molecules_do_not_supply_support(self):
        reads = [read(TEMPLATE, 0), read(TEMPLATE, 1), read('T' + TEMPLATE[1:], 2)]
        normalized, _ = normalize(reads, PROFILE, [0, 0, 1])
        self.assertEqual(normalized, reads)
        self.assertEqual(normalize(reads[:1], PROFILE)[0], reads[:1])

    def test_ambiguous_physical_placement_abstains(self):
        reads = [read(TEMPLATE, i) for i in range(3)]
        placements = tuple(RawPlacement(i, 0, False, 0, 100) for i in range(3))
        selected, diagnostics = seed_group(ProgressiveSequencePool.from_reads(reads),
                                           placements + (RawPlacement(1, 2, False, 0, 100),), PROFILE)
        self.assertEqual(selected, (0,))
        self.assertEqual(diagnostics['ambiguous_placements'], 1)

    def test_accuracy_gate_counts_losses_even_when_other_coordinates_are_gained(self):
        def metrics(items):
            return dict(diagnostic_mosaic_contigs=0,
                nonduplicated_accuracy_coordinate_states=[
                    dict(reference=0, position_0based=position, status=status)
                    for position, status in items])
        before = metrics([(0, 'concordant_correct'), (1, 'concordant_correct')])
        after = metrics([(1, 'discordant'), (2, 'concordant_correct'),
                         (3, 'concordant_correct'), (4, 'concordant_incorrect')])
        self.assertEqual(compare(before, after), dict(lost_correct_coordinates=2,
            new_discordant_coordinates=1, new_incorrect_coordinates=1,
            extra_mosaic_contigs=0))


if __name__ == '__main__':
    unittest.main()
