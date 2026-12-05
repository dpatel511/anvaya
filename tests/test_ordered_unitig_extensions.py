"""Indexed open-fork controls with 0-based physical raw-read coordinates."""
from pathlib import Path
import random
import sys
import unittest

from anvaya.exact_string_graph import ExactEdge, assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from ordered_unitig_extensions import _spelling, extend
from supported_unitig_joins import join


def fixture():
    rng = random.Random(2026101201)
    bases = list(''.join(rng.choices('ACGT', k=190)))
    bases[60] = bases[70] = 'C'
    reference = ''.join(bases)
    reads = [Read('source', reference[:110], (35,)*110),
             Read('middle', 'T'+reference[61:150], (35,)*90),
             Read('end', 'T'+reference[71:160], (35,)*90),
             Read('source_donor', reference[30:105], (35,)*75),
             Read('middle_donor', reference[65:135], (35,)*70)]
    return reference, reads, DamageProfile((.25,)*5, (.25,)*5)


class OrderedUnitigExtensionTests(unittest.TestCase):
    def test_indexed_damage_fork_becomes_one_correct_path(self):
        reference, reads, profile = fixture()
        pool, _ = evidence_pool(reads, assemble_exact_unitigs(reads))
        self.assertEqual(len(pool.derived), 3)
        self.assertEqual(join(pool, profile)[1]['joins'], 0)
        result, audit = extend(pool, profile)
        self.assertEqual(audit['counts']['ordered_redundant_edges'], 1)
        self.assertEqual(audit['joins'], 2)
        self.assertEqual(len(result.derived), 1)
        self.assertEqual(result.derived[0].current.sequence,
                         min(reference[:160], reverse_complement(reference[:160])))
        self.assertIs(result.records, pool.records)
        self.assertEqual({p.read_index for ps in result.provenance_placements for p in ps}, set(range(5)))
        self.assertEqual(len(result.derived[0].raw_placements), 5)

    def test_reverse_complements_and_input_order_preserve_geometry(self):
        reference, reads, profile = fixture()
        expected = min(reference[:160], reverse_complement(reference[:160]))
        for inputs in (list(reversed(reads)), [Read(r.name, reverse_complement(r.sequence), tuple(reversed(r.qualities)))
                                             for r in reversed(reads)]):
            pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
            result, audit = extend(pool, profile)
            self.assertEqual(audit['joins'], 2)
            self.assertEqual(result.derived[0].current.sequence, expected)
            for p in result.provenance_placements[0]:
                oriented = reverse_complement(inputs[p.read_index].sequence) if p.reverse else inputs[p.read_index].sequence
                segment = result.derived[0].current.sequence[p.offset:p.offset+len(oriented)]
                self.assertEqual(sum(a != b for a, b in zip(segment, oriented)), int(inputs[p.read_index].name in ('middle','end')))

    def test_zero_profile_and_two_independent_molecules_abstain(self):
        _, reads, profile = fixture()
        for ids, rates in ((None, DamageProfile((), ())), ([0,1,2,0,1], profile)):
            pool, _ = evidence_pool(reads, assemble_exact_unitigs(reads), ids)
            result, audit = extend(pool, rates)
            self.assertIs(result, pool)
            self.assertEqual(audit['joins'], 0)
            self.assertEqual(audit['counts']['ordered_redundant_edges'], 0)

    def test_unsupported_internal_mismatch_remains_a_competitor(self):
        reference, reads, profile = fixture()
        changed = list(reads[2].sequence)
        changed[30] = next(b for b in 'ACGT' if b != changed[30])
        inputs = [*reads[:2], Read('end', ''.join(changed), (35,)*90), *reads[3:]]
        pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
        result, audit = extend(pool, profile)
        self.assertEqual(audit['counts']['ordered_redundant_edges'], 0)
        self.assertEqual({p.read_index for ps in result.provenance_placements for p in ps}, set(range(5)))
        self.assertTrue(any(r.current.sequence in (inputs[2].sequence, reverse_complement(inputs[2].sequence)) for r in result.derived))

    def test_divergent_extension_is_not_collapsed(self):
        _, reads, profile = fixture()
        bases = list(reads[2].sequence)
        bases[-1] = next(b for b in 'ACGT' if b != bases[-1])
        alternate = Read('alternate', ''.join(bases), (35,)*90)
        inputs = [*reads, alternate]
        pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
        result, audit = extend(pool, profile)
        sequences = {r.current.sequence for r in result.derived}
        for read in (reads[2], alternate):
            self.assertIn(min(read.sequence, reverse_complement(read.sequence)), sequences)
        self.assertEqual({p.read_index for ps in result.provenance_placements for p in ps}, set(range(6)))
        self.assertGreater(audit['counts'].get('competing_ends', 0), 0)

    def test_inconsistent_correction_history_has_no_spelling(self):
        reference, _, _ = fixture()
        sequences = (reference[:110], reference[60:150], reference[70:160])
        path = (ExactEdge((0,False),(1,False),60,50,((80,'C'),)),
                ExactEdge((1,False),(2,False),10,80,((20,'G'),)))
        self.assertIsNone(_spelling(sequences, path))


if __name__ == '__main__':
    unittest.main()
