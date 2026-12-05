"""Closed branch geometry and raw evidence controls; coordinates 0-based."""
from dataclasses import replace
from pathlib import Path
import random
import sys
import unittest

from anvaya.exact_string_graph import (EvidencePlacement, ExactEdge, ExactStringGraph,
    _mirror, _unitigs, assemble_exact_unitigs, evidence_pool)
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from controlled_assembly import score
from exact_branch_reconciliation import reconcile
from phase_first_validation import compare


def diamond(variant=False):
    rng = random.Random(2026100203)
    reference = ''.join(rng.choice('ACGT') for _ in range(300))
    intervals = [(0, 100), (40, 140), (80, 180), (100, 200), (140, 240), (180, 280)]
    if variant:
        intervals = [(0, 80), (40, 120), (80, 180), (80, 180), (140, 220), (180, 260)]
    sequences = [reference[a:b] for a, b in intervals]
    if variant:
        bases = list(sequences[3])
        bases[50] = next(b for b in 'ACGT' if b != bases[50])
        sequences[3] = ''.join(bases)
    reads = [Read(str(i), s, (35,)*len(s)) for i, s in enumerate(sequences)]
    edges = {}
    for a, b in ((0, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, 5)):
        shift = intervals[b][0]-intervals[a][0]
        edge = ExactEdge((a, False), (b, False), shift, len(sequences[a])-shift)
        edges[edge.source, edge.target] = edge
        mirror = _mirror(edge, sequences)
        edges[mirror.source, mirror.target] = mirror
    sequences, edges = tuple(sequences), tuple(edges.values())
    graph = ExactStringGraph(sequences, edges, edges,
        _unitigs(sequences, {(e.source, e.target): e for e in edges}),
        tuple(EvidencePlacement(i, i, False, 0) for i in range(len(reads))), 0, 0)
    return reference, reads, [(0, a, b, False) for a, b in intervals], graph


class ExactBranchReconciliationTests(unittest.TestCase):
    def test_closed_diamond_contracts_without_changing_raw_or_correct_coordinates(self):
        # Artificially omitted cross-edge isolates the contraction operation.
        # This is not evidence that the complete indexed core needs contraction.
        reference, reads, origins, graph = diamond()
        snapshot = tuple(reads)
        candidate, audit = reconcile(graph, reads)
        self.assertEqual(audit['contractions'], 1)
        self.assertEqual([u.sequence for u in candidate.unitigs],
                         [min(reference[:280], reverse_complement(reference[:280]))])
        before, _ = evidence_pool(reads, graph)
        after, placements = evidence_pool(reads, candidate)
        self.assertEqual(placements['missing_raw_reads'], 0)
        self.assertEqual(placements['placed_raw_reads'], len(reads))
        self.assertEqual(tuple(r.raw for r in after.records), snapshot)
        self.assertEqual(tuple(reads), snapshot)
        old = score(before, [reference], origins, include_coordinate_states=True)
        new = score(after, [reference], origins, include_coordinate_states=True)
        self.assertFalse(any(compare(old, new).values()))
        self.assertEqual(new['mismatches'], 0)

    def test_complete_index_already_resolves_the_diamond(self):
        _, reads, _, _ = diamond()
        graph = assemble_exact_unitigs(reads)
        self.assertEqual(len(graph.unitigs), 1)
        result, audit = reconcile(graph, reads)
        self.assertIs(result, graph)
        self.assertEqual(audit['contractions'], 0)

    def test_real_alternative_allele_is_preserved(self):
        _, reads, _, graph = diamond(variant=True)
        result, audit = reconcile(graph, reads)
        self.assertIs(result, graph)
        self.assertEqual(audit['contractions'], 0)
        self.assertGreater(audit['counts'].get('different_sequence', 0), 0)

    def test_external_predecessor_and_dead_end_abstain(self):
        reference, reads, _, graph = diamond()
        for extra in (True, False):
            edges = {(e.source, e.target): e for e in graph.reduced_edges}
            sequences, raw_reads = graph.topology_sequences, reads
            if extra:
                # A separate predecessor; the existing left flank would merely
                # make a larger valid closed region.
                sequences = (*sequences, reference[20:120])
                raw_reads = [*reads, Read('external', sequences[-1], (35,)*100)]
                edge = ExactEdge((6, False), (2, False), 60, 40)
                edges[edge.source, edge.target] = edge
                mirror = _mirror(edge, sequences)
                edges[mirror.source, mirror.target] = mirror
            else:
                edge = edges.pop(((3, False), (4, False)))
                mirror = _mirror(edge, graph.topology_sequences)
                edges.pop((mirror.source, mirror.target))
            altered = replace(graph, topology_sequences=sequences, reduced_edges=tuple(edges.values()))
            result, audit = reconcile(altered, raw_reads)
            self.assertIs(result, altered)
            self.assertEqual(audit['contractions'], 0)

    def test_reverse_complement_and_input_order_preserve_raw_geometry(self):
        reference, reads, origins, graph = diamond()
        reversed_reads = [Read(r.name, reverse_complement(r.sequence), r.qualities) for r in reads]
        sequences = tuple(r.sequence for r in reversed_reads)
        edges = tuple(replace(e, source=(e.source[0], not e.source[1]),
                              target=(e.target[0], not e.target[1])) for e in graph.reduced_edges)
        transformed = replace(graph, topology_sequences=sequences, reduced_edges=edges)
        result, audit = reconcile(transformed, reversed_reads)
        self.assertEqual(audit['contractions'], 1)
        pool, placements = evidence_pool(reversed_reads, result)
        reversed_origins = [(r, a, b, True) for r, a, b, _ in origins]
        self.assertEqual(score(pool, [reference], reversed_origins)['mismatches'], 0)
        self.assertEqual(placements['placed_raw_reads'], len(reads))
        order = (5, 3, 1, 4, 2, 0)
        remap = {old: new for new, old in enumerate(order)}
        edges = tuple(replace(e, source=(remap[e.source[0]], e.source[1]),
                             target=(remap[e.target[0]], e.target[1])) for e in graph.reduced_edges)
        permuted = replace(graph, topology_sequences=tuple(graph.topology_sequences[i] for i in order),
            reduced_edges=edges, evidence_placements=tuple(replace(p, topology_node=remap[p.topology_node])
                                                         for p in graph.evidence_placements))
        result, _ = reconcile(permuted, reads)
        self.assertEqual([u.sequence for u in result.unitigs], [u.sequence for u in reconcile(graph, reads)[0].unitigs])
        pool, _ = evidence_pool(reads, result)
        self.assertEqual(score(pool, [reference], origins)['mismatches'], 0)

    def test_conflicting_coordinates_abstain(self):
        _, reads, _, graph = diamond()
        edges = {(e.source, e.target): e for e in graph.reduced_edges}
        edge = edges[(3, False), (4, False)]
        changed = replace(edge, shift=edge.shift+1, overlap=edge.overlap-1)
        edges[changed.source, changed.target] = changed
        mirror = _mirror(changed, graph.topology_sequences)
        edges[mirror.source, mirror.target] = mirror
        altered = replace(graph, reduced_edges=tuple(edges.values()))
        result, audit = reconcile(altered, reads)
        self.assertIs(result, altered)
        self.assertEqual(audit['contractions'], 0)


if __name__ == '__main__':
    unittest.main()
