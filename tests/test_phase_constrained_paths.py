import random
import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.reads import Read

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from phase_constrained_paths import extract, maximal_intervals


class PhaseConstrainedPathsTests(unittest.TestCase):
    def test_conflict_across_conserved_middle_stops_complete_path(self):
        self.assertEqual(maximal_intervals((0, 1, 2), {(0, 2)}), ((0, 2), (1, 3)))
        self.assertEqual(maximal_intervals((2, 1, 0), {(0, 2)}), ((0, 2), (1, 3)))

    def test_intervals_match_exhaustive_oracle(self):
        rng = random.Random(92801)
        for size in range(1, 10):
            for _ in range(20):
                nodes = tuple(range(size))
                conflicts = {(a, b) for a in nodes for b in nodes
                             if a < b and rng.random() < .2}
                valid = {(a, b) for a in nodes for b in range(a + 1, size + 1)
                         if not any(a <= x < b and a <= y < b for x, y in conflicts)}
                expected = {p for p in valid if not any(
                    q != p and q[0] <= p[0] and p[1] <= q[1] for q in valid)}
                self.assertEqual(set(maximal_intervals(nodes, conflicts)), expected)

    def test_graph_split_preserves_all_raw_provenance(self):
        rng = random.Random(92802)
        truth = ''.join(rng.choice('ACGT') for _ in range(180))
        reads = [Read(str(i), truth[i:i + 100]) for i in (0, 40, 80)]
        graph = assemble_exact_unitigs(reads)
        self.assertEqual(len(graph.unitigs), 1)
        unchanged, _ = extract(graph, set(), [0, 1, 2])
        self.assertEqual(unchanged, graph)
        split, diagnostics = extract(graph, {(0, 2)}, [0, 1, 2])
        self.assertEqual(sorted(len(u.sequence) for u in split.unitigs), [140, 140])
        self.assertEqual(diagnostics['path_splits'], 1)
        pool, _ = evidence_pool(reads, split)
        self.assertEqual({p.read_index for ps in pool.provenance_placements for p in ps}, {0, 1, 2})
        self.assertFalse(any(p.read_index == 1 for r in pool.derived for p in r.raw_placements))

    def test_collapsed_conflict_is_failure_not_silently_ignored(self):
        graph = assemble_exact_unitigs([Read('a', 'A' * 40), Read('b', 'A' * 40)])
        with self.assertRaisesRegex(ValueError, 'collapsed'):
            extract(graph, {(0, 1)}, [0, 1])

    def test_two_offsets_on_same_node_remain_unresolved(self):
        graph = assemble_exact_unitigs([
            Read('parent', 'AAAACCCCAAAACCCC'), Read('child', 'AAAACCCC'),
        ], minimum_overlap=4)
        unchanged, diagnostics = extract(graph, {(0, 1)}, [0, 1])
        self.assertEqual(unchanged, graph)
        self.assertEqual(diagnostics['unresolved_conflict_pairs'], 1)
        self.assertEqual(diagnostics['topology_conflicts'], 0)


if __name__ == '__main__':
    unittest.main()
