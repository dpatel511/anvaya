"""Synthetic graph motifs for research-only linked path threading."""

import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import ExactEdge, ExactStringGraph, _mirror
from anvaya.sequences import reverse_complement


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from phase_path_threading import thread_paths  # noqa: E402


SEQUENCES = ("AAAACCCC", "GGATCCCC", "CCCCGGGG", "GGGGAAAA", "GGGGTACA")


def graph(duplicate_middle=False):
    sequences = SEQUENCES + (("CCCCGGGG",) if duplicate_middle else ())
    middle_nodes = (2, 5) if duplicate_middle else (2,)
    edges = []
    for middle in middle_nodes:
        for source in (0, 1):
            edge = ExactEdge((source, False), (middle, False), 4, 4)
            edges.extend((edge, _mirror(edge, sequences)))
        for target in (3, 4):
            edge = ExactEdge((middle, False), (target, False), 4, 4)
            edges.extend((edge, _mirror(edge, sequences)))
    return ExactStringGraph(sequences, tuple(edges), tuple(edges), (), (), 0, 0)


def labels():
    return {
        0: {(0, 0): (2, 0)}, 1: {(0, 0): (2, 1)},
        3: {(0, 0): (2, 0)}, 4: {(0, 0): (2, 1)},
    }


class PhasePathThreadingTests(unittest.TestCase):
    def test_linked_alleles_pass_through_shared_node(self):
        paths, diagnostics = thread_paths(graph(), labels())
        self.assertEqual(diagnostics, {})
        self.assertEqual(len(paths), 2)
        expected = ("AAAACCCCGGGGAAAA", "GGATCCCCGGGGTACA")
        self.assertEqual(
            {path.sequence for path in paths},
            {min(sequence, reverse_complement(sequence)) for sequence in expected},
        )
        self.assertEqual({path.label for path in paths}, {(2, 0), (2, 1)})

    def test_unlinked_markers_do_not_span_branch(self):
        unlinked = labels()
        unlinked[3] = {(0, 1): (2, 0)}
        unlinked[4] = {(0, 1): (2, 1)}
        paths, _ = thread_paths(graph(), unlinked)
        self.assertEqual(paths, ())

    def test_two_state_compatible_walks_abstain(self):
        paths, diagnostics = thread_paths(graph(duplicate_middle=True), labels())
        self.assertEqual(paths, ())
        self.assertEqual(diagnostics.get("ambiguous_or_unreachable_walks"), 2)


if __name__ == "__main__":
    unittest.main()
