import unittest
from types import SimpleNamespace

from anvaya.damage_string_graph import _damage_compatible_edge
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


class ProfileEdgeGateTests(unittest.TestCase):
    def test_profile_magnitude_changes_research_edge_decision(self):
        for original, damaged, position in (("C", "T", 0), ("G", "A", 30)):
            with self.subTest(original=original):
                sequence = "A" * 31
                source = sequence[:position] + original + sequence[position + 1:]
                target = sequence[:position] + damaged + sequence[position + 1:]
                reads = [
                    Read(str(index), value, (35,) * 31)
                    for index, value in enumerate((source, target, target))
                ]
                candidates = [
                    SimpleNamespace(
                        read_index=index, offset=0, reverse=False,
                        sequence=read.sequence,
                    )
                    for index, read in enumerate(reads)
                ]
                low = DamageProfile((0.005,) * 5, (0.005,) * 5)
                high = DamageProfile((0.25,) * 5, (0.25,) * 5)
                args = (reads, [0, 1, 2], source, target, 0)
                self.assertEqual(
                    _damage_compatible_edge(*args, low, candidates)[1],
                    "damage_compatible",
                )
                self.assertEqual(
                    _damage_compatible_edge(
                        *args, low, candidates, profile_posterior_gate=True,
                    )[1],
                    "profile_uncertain",
                )
                self.assertEqual(
                    _damage_compatible_edge(
                        *args, high, candidates, profile_posterior_gate=True,
                    ),
                    (((position, original),), "damage_compatible"),
                )

    def test_reverse_raw_end_and_duplicate_molecule(self):
        source = "A" * 30 + "G"
        target = "A" * 31
        oriented = (source, target, target)
        reads = [
            Read(str(index), reverse_complement(value), (35,) * 31)
            for index, value in enumerate(oriented)
        ]
        reads.append(Read("duplicate", reads[0].sequence, (25,) * 31))
        candidates = [
            SimpleNamespace(
                read_index=index, offset=0, reverse=True,
                sequence=oriented[index % 3],
            )
            for index in range(4)
        ]
        profile = DamageProfile((0.25,) * 5, (0.0,) * 5)
        result = _damage_compatible_edge(
            reads, [0, 1, 2, 0], source, target, 0, profile, candidates,
            profile_posterior_gate=True,
        )
        self.assertEqual(result, (((30, "G"),), "damage_compatible"))


if __name__ == "__main__":
    unittest.main()
