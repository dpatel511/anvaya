import random
import unittest

from anvaya.damage_placements import (
    candidate_damage_placements, topology_consistent_placements,
)
from anvaya.exact_string_graph import (
    EvidencePlacement, ExactEdge, ExactStringGraph, ExactUnitig,
)
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def exhaustive(reads, nodes, profile):
    result = set()
    for raw_index, read in enumerate(reads):
        for node_index, node in enumerate(nodes):
            for reverse in (False, True):
                for offset in range(len(node) - len(read.sequence) + 1):
                    mismatches = []
                    for raw_position, observed in enumerate(read.sequence):
                        node_position = offset + (
                            len(read.sequence) - 1 - raw_position
                            if reverse else raw_position
                        )
                        latent = node[node_position]
                        if reverse:
                            latent = reverse_complement(latent)
                        if latent == observed:
                            continue
                        distance_3p = len(read.sequence) - 1 - raw_position
                        allowed = (
                            read.qualities is not None
                            and read.qualities[raw_position] >= 20
                            and (
                                latent == "C" and observed == "T"
                                and raw_position < len(profile.five_prime_ct)
                                and profile.five_prime_ct[raw_position] > 0
                                or latent == "G" and observed == "A"
                                and distance_3p < len(profile.three_prime_ga)
                                and profile.three_prime_ga[distance_3p] > 0
                            )
                        )
                        if not allowed:
                            break
                        mismatches.append(raw_position)
                    else:
                        if mismatches:
                            result.add((raw_index, node_index, reverse, offset,
                                        tuple(sorted(mismatches))))
    return result


class DamagePlacementTests(unittest.TestCase):
    def test_terminal_damage_and_reverse_complement_geometry(self):
        profile = DamageProfile((.25,), (.25,))
        nodes = ("CCCCAAAA", "TTTTGGGG", "AAAAGGGG")
        reads = [
            Read("forward_5p", "TCCCAAAA", (35,) * 8),
            Read("reverse_5p", "TCCCAAAA", (35,) * 8),
            Read("forward_3p", "AAAAGGGA", (35,) * 8),
            Read("internal_error", "CCTCAAAA", (35,) * 8),
            Read("low_quality", "TCCCAAAA", (10,) + (35,) * 7),
        ]
        actual = candidate_damage_placements(reads, nodes, profile)
        keys = {
            (item.raw_index, item.topology_node, item.reverse, item.offset,
             item.mismatch_raw_positions)
            for item in actual
        }
        self.assertIn((0, 0, False, 0, (0,)), keys)
        self.assertIn((1, 1, True, 0, (0,)), keys)
        self.assertIn((2, 2, False, 0, (7,)), keys)
        self.assertFalse(any(item[0] in (3, 4) for item in keys))

    def test_index_matches_exhaustive_oracle_on_variable_lengths(self):
        rng = random.Random(28017)
        nodes = tuple(
            "".join(rng.choice("ACGT") for _ in range(45)) for _ in range(4)
        )
        profile = DamageProfile((.25, .1), (.25, .1))
        reads = []
        for index in range(80):
            node = rng.choice(nodes)
            length = rng.randint(8, 30)
            start = rng.randrange(len(node) - length + 1)
            sequence = node[start:start + length]
            if rng.randrange(2):
                sequence = reverse_complement(sequence)
            observed = list(sequence)
            for position in (0, 1, length - 2, length - 1):
                if rng.randrange(2) and position < 2 and observed[position] == "C":
                    observed[position] = "T"
                elif rng.randrange(2) and position >= length - 2 and observed[position] == "G":
                    observed[position] = "A"
            reads.append(Read(f"r{index}", "".join(observed), (35,) * length))
        actual = {
            (item.raw_index, item.topology_node, item.reverse, item.offset,
             item.mismatch_raw_positions)
            for item in candidate_damage_placements(reads, nodes, profile)
        }
        expected = exhaustive(reads, nodes, profile)
        self.assertTrue(expected)
        self.assertEqual(actual, expected)

    def test_no_intact_seed_falls_back_to_exhaustive_search(self):
        profile = DamageProfile((.25,) * 5, (.25,) * 5)
        reads = [Read("short", "TCCCAAAA", (35,) * 8)]
        nodes = ("CCCCAAAA",)
        self.assertEqual(
            len(candidate_damage_placements(reads, nodes, profile)), 1
        )

    def test_only_same_unbranched_coordinate_qualifies(self):
        nodes = ("AAAACCCC", "TCCCGGGG")
        edge = ExactEdge((0, False), (1, False), 4, 4, ((4, "T"),))
        unitig = ExactUnitig("AAAATCCCGGGG", ((0, False, 0), (1, False, 4)))
        profile = DamageProfile((.25,), (.25,))
        for raw in ("TCCC", "GGGA"):
            with self.subTest(raw=raw):
                reads = [Read("damaged", raw, (35,) * 4)]
                reverse = raw == "GGGA"
                graph = ExactStringGraph(
                    nodes, (edge,), (edge,), (unitig,),
                    (EvidencePlacement(0, 1, reverse, 0),), 0, 0,
                )
                candidates = candidate_damage_placements(reads, nodes, profile)
                accepted = topology_consistent_placements(graph, reads, candidates)
                self.assertEqual(
                    [(item.topology_node, item.reverse, item.offset) for item in accepted],
                    [(0, reverse, 4)],
                )
                disconnected = ExactStringGraph(
                    nodes, (edge,), (),
                    (ExactUnitig(nodes[0], ((0, False, 0),)),
                     ExactUnitig(nodes[1], ((1, False, 0),))),
                    graph.evidence_placements, 0, 0,
                )
                self.assertEqual(
                    topology_consistent_placements(disconnected, reads, candidates), ()
                )
                branched = ExactStringGraph(
                    nodes, (edge,), (edge,),
                    (unitig, ExactUnitig(nodes[0], ((0, False, 0),))),
                    graph.evidence_placements, 0, 0,
                )
                self.assertEqual(
                    topology_consistent_placements(branched, reads, candidates), ()
                )


if __name__ == "__main__":
    unittest.main()
