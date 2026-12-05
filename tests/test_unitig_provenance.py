"""Topology provenance must survive consensus eligibility filtering."""

import random
import unittest

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


class UnitigProvenanceTests(unittest.TestCase):
    def assert_spelling(self, reads, graph, pool):
        self.assertEqual(len(pool.provenance_placements), len(graph.unitigs))
        for unitig, placements in zip(graph.unitigs, pool.provenance_placements):
            self.assertEqual(len(placements), len(set(placements)))
            for placement in placements:
                raw = reads[placement.read_index].sequence
                oriented = reverse_complement(raw) if placement.reverse else raw
                self.assertEqual(unitig.sequence[placement.offset:placement.offset + len(raw)], oriented)

    def test_shared_branch_is_retained_without_duplicating_votes(self):
        reads = [Read('stem', 'AAAACGTC'), Read('a', 'CGTCGGAA'), Read('b', 'CGTCATAT')]
        for transformed in (reads, [Read(r.name, reverse_complement(r.sequence)) for r in reversed(reads)]):
            graph = assemble_exact_unitigs(transformed, minimum_overlap=4)
            pool, diagnostics = evidence_pool(transformed, graph)
            self.assert_spelling(transformed, graph, pool)
            stem = next(i for i, r in enumerate(transformed) if r.name == 'stem')
            self.assertEqual(sum(p.read_index == stem for ps in pool.provenance_placements for p in ps), 2)
            self.assertFalse(any(p.read_index == stem for r in pool.active_derived for p in r.raw_placements))
            self.assertEqual(diagnostics['ambiguous_raw_indices'], [stem])
            polished, _ = project_raw_consensus(pool, DamageProfile((), ()))
            self.assertEqual([r.sequence for r in polished], [u.sequence for u in graph.unitigs])

    def test_containment_alternatives_keep_offsets_and_orientation(self):
        reads = [Read('a', 'AAAACCCGTTGG'), Read('b', 'TTTAACCCGTTAA'), Read('child', 'AACCCGTT')]
        graph = assemble_exact_unitigs(reads, minimum_overlap=5)
        pool, diagnostics = evidence_pool(reads, graph)
        self.assert_spelling(reads, graph, pool)
        self.assertGreater(sum(p.read_index == 2 for ps in pool.provenance_placements for p in ps), 1)
        self.assertIn(2, diagnostics['ambiguous_raw_indices'])

    def test_single_unitig_collapses_equivalent_containment_mappings(self):
        rng = random.Random(731)
        sequence = ''.join(rng.choice('ACGT') for _ in range(120))
        reads = [Read('a', sequence[:80]), Read('b', sequence[40:]), Read('child', sequence[45:65])]
        graph = assemble_exact_unitigs(reads, minimum_overlap=30)
        pool, diagnostics = evidence_pool(reads, graph)
        self.assert_spelling(reads, graph, pool)
        self.assertEqual(len(graph.unitigs), 1)
        self.assertEqual(len(pool.provenance_placements[0]), 3)
        self.assertEqual(diagnostics['placed_raw_reads'], 3)


if __name__ == '__main__':
    unittest.main()
