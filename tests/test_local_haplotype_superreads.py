"""Research-only local super-read safety motifs."""

import random
import sys
import unittest
from pathlib import Path

from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from local_haplotype_superreads import local_superreads  # noqa: E402


RNG = random.Random(62344)
TEMPLATE = "".join(RNG.choice("ACGT") for _ in range(80))


class LocalHaplotypeSuperreadTests(unittest.TestCase):
    def test_terminal_damage_is_corrected_without_changing_raw_reads(self):
        source = "C" + TEMPLATE[1:]
        reads = [Read(str(index), source, (35,) * 80) for index in range(3)]
        reads.append(Read("damaged", "T" + source[1:], (35,) * 80))
        result, diagnostics = local_superreads(reads, DamageProfile((.25,), ()))
        self.assertIn(source, {item.sequence for item in result})
        self.assertEqual(reads[-1].sequence[0], "T")
        self.assertEqual(diagnostics["represented_molecules"], 4)

    def test_supported_internal_alleles_remain_separate(self):
        major = TEMPLATE[:40] + "C" + TEMPLATE[41:]
        minor = TEMPLATE[:40] + "T" + TEMPLATE[41:]
        reads = [Read(str(index), sequence, (35,) * 80)
                 for index, sequence in enumerate((major, major, major,
                                                   minor, minor, minor))]
        result, _ = local_superreads(reads, DamageProfile((.25,), ()))
        sequences = {item.sequence for item in result}
        self.assertIn(major, sequences)
        self.assertIn(minor, sequences)
        self.assertFalse(any(item.molecules == tuple(range(6)) for item in result))

    def test_reverse_complement_evidence(self):
        reads = [Read("forward", TEMPLATE, (35,) * 80),
                 Read("reverse", reverse_complement(TEMPLATE), (35,) * 80)]
        result, _ = local_superreads(reads, DamageProfile((), ()))
        self.assertIn(TEMPLATE, {item.sequence for item in result})

    def test_duplicate_molecule_cannot_create_two_read_consensus(self):
        reads = [Read("one", TEMPLATE, (35,) * 80),
                 Read("copy", TEMPLATE, (35,) * 80)]
        result, _ = local_superreads(reads, DamageProfile((), ()), [0, 0])
        self.assertEqual(result, ())


if __name__ == "__main__":
    unittest.main()
