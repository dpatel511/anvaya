import csv
import io
import unittest
from dataclasses import replace

from anvaya.exact_string_graph import (
    EvidencePlacement, ExactEdge, ExactStringGraph, assemble_exact_unitigs,
)
from anvaya.graph_evidence import (
    call_graph_conflicts, graph_base_evidence, select_linear_paths,
    write_damage_graph, write_exact_graph,
)
from anvaya.reads import Read
from anvaya.raw_consensus import DamageProfile
from anvaya.sequences import reverse_complement


class GraphEvidenceTests(unittest.TestCase):
    def test_overlap_equivalent_containment_votes_once_per_molecule(self):
        reads = [
            Read("left", "AAAACCCC"),
            Read("right", "CCCCGGGG"),
            Read("shared", "CCCC"),
        ]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        evidence = graph_base_evidence(graph, reads)
        self.assertEqual(evidence["unresolved_read_bases"], 0)
        self.assertEqual(evidence["represented_read_bases"], 20)
        self.assertEqual(
            sum(len(votes) == 3 for votes in evidence["molecule_bases"].values()), 4
        )

        same_molecule = graph_base_evidence(graph, reads, [7, 7, 8])
        self.assertEqual(
            sum(len(votes) == 2 for votes in same_molecule["molecule_bases"].values()), 4
        )

    def test_unlinked_alternative_placements_remain_unresolved(self):
        reads = [
            Read("left", "AAAACCCC"),
            Read("right", "CCCCGGGG"),
            Read("shared", "CCCC"),
        ]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        disconnected = replace(graph, reduced_edges=())
        evidence = graph_base_evidence(disconnected, reads)
        self.assertEqual(evidence["unresolved_read_bases"], 4)

    def test_reverse_complement_overlap_equates_the_same_graph_bases(self):
        reads = [
            Read("left", "AAAACCCC"),
            Read("right_reverse", "TTTTGGGG"),
            Read("shared", "CCCC"),
        ]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        evidence = graph_base_evidence(graph, reads)
        self.assertEqual(evidence["unresolved_read_bases"], 0)
        self.assertEqual(
            sum(len(votes) == 3 for votes in evidence["molecule_bases"].values()), 4
        )

    def test_corrected_overlap_keeps_disagreeing_raw_bases_separate(self):
        left, right = "AAAACCCC", "CCCTGGGG"
        for latent in ("C", "T"):
            with self.subTest(latent=latent):
                edge = ExactEdge((0, False), (1, False), 4, 4, ((7, latent),))
                graph = ExactStringGraph(
                    (left, right), (edge,), (edge,), (),
                    (EvidencePlacement(0, 0, False, 0), EvidencePlacement(1, 1, False, 0)),
                    0, 0,
                )
                evidence = graph_base_evidence(graph, [Read("left", left), Read("right", right)])
                self.assertEqual(evidence["correction_conflict_positions"], 1)
                self.assertEqual(evidence["represented_read_bases"], 16)
                self.assertEqual(
                    sum(len(votes) == 2 for votes in evidence["molecule_bases"].values()), 3
                )
                self.assertEqual(evidence["unresolved_read_bases"], 0)

    def test_graph_conflict_call_uses_independent_molecules_not_edge_proposal(self):
        left, right = "AAAACCCC", "CCCTGGGG"
        edge = ExactEdge((0, False), (1, False), 4, 4, ((7, "T"),))
        reads = [
            *(Read(f"left_{index}", left, (35,) * 8) for index in range(3)),
            Read("right", right, (35,) * 8),
        ]
        graph = ExactStringGraph(
            (left, right), (edge,), (edge,), (),
            tuple(EvidencePlacement(index, 0 if index < 3 else 1, False, 0)
                  for index in range(4)),
            0, 0,
        )
        calls = call_graph_conflicts(graph, reads, DamageProfile((), ()))
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["source_position_0based"], 7)
        self.assertEqual(calls[0]["target_position_0based"], 3)
        self.assertEqual(calls[0]["edge_proposed_base"], "T")
        self.assertEqual(calls[0]["called_base"], "C")

        mirror = ExactEdge((1, True), (0, True), 4, 4, ((4, "A"),))
        reverse_graph = replace(graph, candidate_edges=(mirror,), reduced_edges=(mirror,))
        reverse_call = call_graph_conflicts(
            reverse_graph, reads, DamageProfile((), ()),
        )
        self.assertEqual(reverse_call[0]["called_base"], "G")

        duplicate_molecules = call_graph_conflicts(
            graph, reads, DamageProfile((), ()), [7, 7, 7, 8],
        )
        self.assertEqual(duplicate_molecules[0]["called_base"], "N")

        with self.assertRaisesRegex(ValueError, "reverse-complement edge"):
            write_damage_graph(
                graph, reads, DamageProfile((), ()),
                io.StringIO(), io.StringIO(), io.StringIO(),
            )

        bidirected = replace(
            graph,
            reduced_edges=(edge, mirror),
            candidate_edges=(edge, mirror),
        )
        gfa, placements, conflicts = io.StringIO(), io.StringIO(), io.StringIO()
        write_damage_graph(
            bidirected, reads, DamageProfile((), ()),
            gfa, placements, conflicts,
        )
        links = [line.split("\t") for line in gfa.getvalue().splitlines()
                 if line.startswith("L\t")]
        self.assertEqual(len(links), 1)
        self.assertEqual(links[0][5:], ["3=1X", "NM:i:1"])
        self.assertNotIn("\nP\t", gfa.getvalue())
        self.assertEqual(len(list(csv.DictReader(io.StringIO(placements.getvalue()),
                                                  delimiter="\t"))), 4)
        rows = list(csv.DictReader(io.StringIO(conflicts.getvalue()), delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["called_base"], "C")

    def test_branch_keeps_shared_read_in_graph_without_choosing_a_path(self):
        reads = [
            Read("stem", "AAAACGTC"),
            Read("first", "CGTCGGAA"),
            Read("second", "CGTCATAT"),
        ]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        selected = select_linear_paths(graph, reads)
        gfa, placements = io.StringIO(), io.StringIO()
        write_exact_graph(graph, reads, gfa, placements, selected["eligible_unitig_indices"])

        self.assertEqual(selected["eligible_unitig_indices"], ())
        self.assertEqual(selected["unresolved_unitig_indices"], (0, 1, 2))
        self.assertEqual(selected["graph_placed_reads"], 3)
        lines = gfa.getvalue().splitlines()
        self.assertEqual(sum(line.startswith("S\t") for line in lines), 3)
        self.assertEqual(sum(line.startswith("L\t") for line in lines), 2)
        self.assertFalse(any(line.startswith("P\t") for line in lines))
        rows = list(csv.DictReader(io.StringIO(placements.getvalue()), delimiter="\t"))
        self.assertEqual({int(row["raw_index"]) for row in rows}, {0, 1, 2})
        self.assertEqual(sum(row["raw_index"] == "0" for row in rows), 1)

    def test_clean_chain_emits_one_verified_linear_path(self):
        reads = [
            Read("a", "AAAACCCC"),
            Read("b", "AACCCCGG"),
            Read("c", "CCCCGGTT"),
        ]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        selected = select_linear_paths(graph, reads)
        gfa, placements = io.StringIO(), io.StringIO()
        write_exact_graph(graph, reads, gfa, placements, selected["eligible_unitig_indices"])

        self.assertEqual(selected["eligible_unitig_indices"], (0,))
        self.assertEqual(graph.unitigs[0].sequence, "AAAACCCCGGTT")
        fields = [line.split("\t") for line in gfa.getvalue().splitlines()]
        segments = {row[1]: row[2] for row in fields if row[0] == "S"}
        links = {
            (row[1], row[2], row[3], row[4]): int(row[5][:-1])
            for row in fields if row[0] == "L"
        }
        paths = [row for row in fields if row[0] == "P"]
        self.assertEqual(len(paths), 1)
        walk = [(item[:-1], item[-1]) for item in paths[0][2].split(",")]
        orient = lambda node: (
            segments[node[0]] if node[1] == "+"
            else reverse_complement(segments[node[0]])
        )
        spelled = orient(walk[0])
        for left, right in zip(walk, walk[1:]):
            direct = (*left, *right)
            mirror = (right[0], "+" if right[1] == "-" else "-",
                      left[0], "+" if left[1] == "-" else "-")
            overlap = links[direct] if direct in links else links[mirror]
            self.assertEqual(spelled[-overlap:], orient(right)[:overlap])
            spelled += orient(right)[overlap:]
        self.assertEqual(spelled, graph.unitigs[0].sequence)
        rows = list(csv.DictReader(io.StringIO(placements.getvalue()), delimiter="\t"))
        self.assertEqual(sorted(int(row["raw_index"]) for row in rows), [0, 1, 2])

    def test_two_reads_from_one_molecule_do_not_support_a_path(self):
        reads = [Read("mate_a", "AAAACCCC"), Read("mate_b", "AACCCCGG")]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        selected = select_linear_paths(graph, reads, molecule_ids=[7, 7])
        self.assertEqual(selected["eligible_unitig_indices"], ())
        self.assertEqual(selected["reasons"], {0: "insufficient_molecules"})

    def test_corrected_link_cannot_be_exported_as_an_exact_match(self):
        reads = [Read("a", "AAAACCCC"), Read("b", "AACCCCGG")]
        graph = assemble_exact_unitigs(reads, minimum_overlap=4)
        graph = replace(graph, reduced_edges=(
            replace(graph.reduced_edges[0], corrections=((0, "C"),)),
            *graph.reduced_edges[1:],
        ))
        with self.assertRaisesRegex(ValueError, "corrected overlaps"):
            select_linear_paths(graph, reads)
        with self.assertRaisesRegex(ValueError, "correction disagrees"):
            graph_base_evidence(graph, reads)


if __name__ == "__main__":
    unittest.main()
