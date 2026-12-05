"""The phase veto cannot invent support or discard an unlabeled edge."""

import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs
from anvaya.reads import Read


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from linked_phase_guard import veto_incompatible_edges  # noqa: E402


class LinkedPhaseGuardTests(unittest.TestCase):
    def setUp(self):
        self.graph = assemble_exact_unitigs([
            Read("left", "AAAACCCC"), Read("right", "CCCCGTTA"),
        ], minimum_overlap=4)
        self.assertEqual(len(self.graph.reduced_edges), 2)

    def test_opposite_linked_labels_veto_both_orientations(self):
        labels = {0: {(0, 0): (2, 0)}, 1: {(0, 0): (2, 1)}}
        guarded, removed = veto_incompatible_edges(self.graph, labels)
        self.assertEqual(removed, 1)
        self.assertEqual(guarded.reduced_edges, ())
        self.assertEqual(len(guarded.unitigs), 2)

    def test_shared_label_keeps_edge(self):
        labels = {0: {(0, 0): (2, 0)}, 1: {(0, 0): (2, 0)}}
        guarded, removed = veto_incompatible_edges(self.graph, labels)
        self.assertEqual(removed, 0)
        self.assertEqual(guarded, self.graph)

    def test_unlinked_read_cannot_veto_edge(self):
        guarded, removed = veto_incompatible_edges(
            self.graph, {0: {(0, 0): (2, 0)}},
        )
        self.assertEqual(removed, 0)
        self.assertEqual(guarded, self.graph)


if __name__ == "__main__":
    unittest.main()
