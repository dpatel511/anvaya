"""Generated investigator controls; no saved cohort or FASTQ execution."""
import csv
import gzip
import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'experiments'))
from saved_break_review import (expected_continuations, index_sequences, origin_transform,
    overlap_gate, prefix_evidence, proposal_votes, query_end, reconstruct, sample_ends, saved_fasta, shared_prefix)
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


class SavedBreakReviewTests(unittest.TestCase):
    def test_saved_header_description_is_not_part_of_join_key(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)/'before.fasta'
            path.write_text('>unitig_1 length=4\nACGT\n')
            self.assertEqual(saved_fasta(path), [Read('unitig_1', 'ACGT')])

    def test_sampling_is_order_independent_and_retains_both_partitions(self):
        names = [f'unitig_{i}' for i in range(20)]
        supported = set(names[:5])
        sample, populations = sample_ends('clean', names, supported, 4)
        self.assertEqual((sample, populations), sample_ends('clean', list(reversed(names)), supported, 4))
        self.assertEqual(populations, dict(supported=10, unresolved=30))
        self.assertEqual(len(sample), 8)
        self.assertEqual(len(set(sample)), 8)
        self.assertEqual({p for p, _, _ in sample}, {'supported', 'unresolved'})

    def test_indexed_dovetail_containment_and_reverse_geometry(self):
        reference = ''.join(random.Random(2026101202).choices('ACGT', k=170))
        # The child is contained, so it must not be called an extension.
        reads = [Read('source', reference[:110]), Read('extension', reverse_complement(reference[60:160])),
                 Read('contained', reference[40:90])]
        anchors, bits = index_sequences(reads, 125)
        source, candidates, trace, _ = query_end(reads, 0, False, anchors, bits, 125)
        self.assertEqual(source, reference[:110])
        self.assertIn((1, True, 60), candidates)
        self.assertFalse(any(t == 2 for t, _, _ in candidates))
        _, mirrored, _, _ = query_end(reads, 1, False, anchors, bits, 125)
        self.assertIn((0, True, 50), mirrored)
        self.assertIn(trace[1, True, 60], ('selected', 'molecule_selection_rejected'))

    def test_three_competing_candidates_have_a_supported_shared_frontier(self):
        reference = ''.join(random.Random(2026101203).choices('ACGT', k=180))
        starts, stops = [0, 60, 70, 80], [110, 140, 160, 150]
        reads = [Read(str(i), reference[a:b], (35,)*(b-a)) for i, (a, b) in enumerate(zip(starts, stops))]
        anchors, bits = index_sequences(reads, 125)
        source, candidates, _, _ = query_end(reads, 0, False, anchors, bits, 125)
        self.assertEqual(len(candidates), 3)
        sequences = [r.sequence for r in reads]
        flanks = [sequences[t][110-p:] for t, _, p in candidates]
        prefix = shared_prefix(flanks)
        self.assertEqual(prefix, reference[110:140])
        eligible = {i: [(i, 0, False, len(r.sequence))] for i, r in enumerate(reads)}
        votes, _ = proposal_votes([(0, False, 0), *candidates], sequences, eligible)
        raw = dict(enumerate(reads))
        profile = DamageProfile((), ())
        self.assertEqual(prefix_evidence(prefix, len(source), votes, raw, profile)['raw_supported_prefix_bases'], 30)
        for target, _, offset in candidates:
            self.assertEqual(overlap_gate(source, sequences[target], offset, votes, raw, profile)[1], 'exact')
        # Duplicate contigs sharing the same original molecule add no support.
        del votes[3]
        self.assertEqual(prefix_evidence(prefix, len(source), votes, raw, profile)['raw_supported_prefix_bases'], 0)

    def test_combined_raw_evidence_can_resolve_a_pair_without_weakening_gate(self):
        bases = list(''.join(random.Random(2026101204).choices('ACGT', k=180)))
        bases[60] = 'C'
        reference = ''.join(bases)
        source, target = reference[:110], 'T'+reference[61:160]
        raw = {i: Read(str(i), s, (35,)*len(s)) for i, s in enumerate((source, target, reference[30:100]))}
        profile = DamageProfile((.25,)*5, (.25,)*5)
        pair = {0: (0, False), 1: (60, False)}
        self.assertEqual(overlap_gate(source, target, 60, pair, raw, profile)[1], 'insufficient_molecules')
        combined = dict(pair)
        combined[2] = (30, False)
        self.assertEqual(overlap_gate(source, target, 60, combined, raw, profile)[1], 'damage_compatible')
        donor = reference[30:60]+'G'+reference[61:100]
        raw[2] = Read('2', donor, (35,)*len(donor))
        self.assertEqual(overlap_gate(source, target, 60, combined, raw, profile)[1], 'non_directional_or_internal')

    def test_origin_proxy_retains_ambiguity_and_matches_reverse_offsets(self):
        origins = [(100, 150, False), (130, 180, False), (600, 650, False)]
        sequences = ['A'*80, 'A'*70]
        self.assertEqual(origin_transform(80, [(0, 0, False, 50), (1, 30, False, 50)], origins, 1000), (False, 100))
        self.assertIsNone(origin_transform(80, [(0, 0, False, 50), (2, 30, False, 50)], origins, 1000))
        transforms = [(False, 100), (True, 780)]  # Second canonical sequence at forward [150,220).
        self.assertEqual(expected_continuations(0, False, sequences, transforms, 1000), [(1, True, 50)])
        self.assertEqual(expected_continuations(1, False, sequences, transforms, 1000), [(0, True, 40)])
        self.assertIsNone(expected_continuations(0, False, sequences, [None, transforms[1]], 1000))

    def test_union_counts_original_observations_once_and_removes_conflicts(self):
        sequences = ['A'*20, 'A'*30]
        eligible = {0: [(0, 5, False, 10)], 1: [(0, 0, False, 10), (1, 10, False, 10)]}
        votes, ambiguous = proposal_votes([(0, False, 0), (1, False, 5)], sequences, eligible)
        self.assertEqual(votes, {0: (5, False), 1: (15, False)})
        self.assertEqual(ambiguous, 0)
        votes, ambiguous = proposal_votes([(0, False, 0), (1, False, 6)], sequences, eligible)
        self.assertNotIn(0, votes)
        self.assertEqual(ambiguous, 1)
        self.assertEqual(proposal_votes([(0, True, 0)], sequences, eligible)[0], {0: (5, True)})

    def test_prefix_support_requires_distinct_raw_strings_and_high_quality(self):
        self.assertEqual(shared_prefix(['ACGT', 'ACGA', 'AC']), 'AC')
        self.assertEqual(shared_prefix(['AC', 'TC']), '')
        self.assertEqual(shared_prefix([]), '')
        profile = DamageProfile((), ())
        raw = {i: Read(str(i), s, (35,)*len(s)) for i, s in enumerate(('AAAC', 'AAGC', 'AATC'))}
        votes = {i: (0, False) for i in raw}
        self.assertEqual(prefix_evidence('AA', 0, votes, raw, profile)['raw_supported_prefix_bases'], 2)
        duplicate = dict(raw)
        duplicate[2] = raw[0]
        self.assertEqual(prefix_evidence('AA', 0, votes, duplicate, profile)['raw_supported_prefix_bases'], 0)
        raw[2] = Read('2', 'AATC', (10,)*4)
        self.assertEqual(prefix_evidence('AA', 0, votes, raw, profile)['raw_supported_prefix_bases'], 0)

    def test_opposing_raw_base_and_reverse_physical_damage_are_not_hidden(self):
        profile = DamageProfile((.25,), (.25,))
        raw = {i: Read(str(i), s, (35,)*len(s)) for i, s in enumerate(('TGCC', 'GACA', 'AGCT'))}
        # All votes are reversed. At contig position 3 they observe complement
        # of raw position zero: A,C,T, so a proposed C must fail posterior.
        result = prefix_evidence('C', 3, {i: (0, True) for i in raw}, raw, profile)
        self.assertEqual(result['raw_supported_prefix_bases'], 0)
        self.assertEqual(result['stop_reason'], 'prefix_posterior_rejected')

    def test_saved_generator_observations_include_errors_even_after_damage(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)/'events.tsv.gz'
            with gzip.open(path, 'wt') as handle:
                writer = csv.writer(handle, delimiter='\t')
                writer.writerow(['read', 'raw_position_0based', 'source_base', 'clean_base', 'damaged_base', 'sequencing_error'])
                writer.writerow(['molecule_0', 0, 'C', 'G', 'A', 1])
            origins = [(0, 4, False)]
            clean = reconstruct({0}, origins, 'CGAT', path, 'clean')[0]
            damaged = reconstruct({0}, origins, 'CGAT', path, 'damaged')[0]
            self.assertEqual(clean.sequence, 'GGAT')
            self.assertEqual(damaged.sequence, 'AGAT')
            self.assertEqual(clean.qualities, (10, 35, 35, 35))


if __name__ == '__main__':
    unittest.main()
