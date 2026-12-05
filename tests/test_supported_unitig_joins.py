"""Raw-supported derived joins, with 0-based physical molecule positions."""
import random
import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from supported_unitig_joins import join


class SupportedUnitigJoinTests(unittest.TestCase):
    def fixture(self):
        rng = random.Random(2026100201)
        bases = list(''.join(rng.choices('ACGT', k=180)))
        bases[60] = 'C'
        reference = ''.join(bases)
        reads = [Read('source', reference[:110], (35,)*110),
                 Read('target', 'T'+reference[61:160], (35,)*100),
                 Read('donor', reference[30:105], (35,)*75)]
        return reference, reads, DamageProfile((.25,)*5, (.25,)*5)

    def test_reconnects_terminal_damage_without_rewriting_raw_evidence(self):
        reference, reads, profile = self.fixture()
        pool, _ = evidence_pool(reads, assemble_exact_unitigs(reads))
        self.assertEqual(len(pool.derived), 2)
        result, audit = join(pool, profile)
        self.assertEqual(audit['joins'], 1)
        self.assertEqual(len(result.derived), 1)
        self.assertEqual(result.derived[0].current.sequence,
                         min(reference[:160], reverse_complement(reference[:160])))
        self.assertIs(result.records, pool.records)
        self.assertEqual({p.read_index for ps in result.provenance_placements for p in ps}, {0,1,2})
        self.assertEqual(audit['placements']['missing_raw_reads'], 0)
        for p in result.provenance_placements[0]:
            oriented = reverse_complement(reads[p.read_index].sequence) if p.reverse else reads[p.read_index].sequence
            segment = result.derived[0].current.sequence[p.offset:p.offset+len(oriented)]
            self.assertEqual(sum(a != b for a,b in zip(segment, oriented)), int(p.read_index == 1))

    def test_reverse_complement_geometry_and_read_order(self):
        reference, reads, profile = self.fixture()
        for transformed in (list(reversed(reads)), [Read(r.name, reverse_complement(r.sequence), r.qualities)
                                                   for r in reversed(reads)]):
            pool, _ = evidence_pool(transformed, assemble_exact_unitigs(transformed))
            result, audit = join(pool, profile)
            self.assertEqual(audit['joins'], 1)
            self.assertEqual(result.derived[0].current.sequence,
                             min(reference[:160], reverse_complement(reference[:160])))

    def test_two_molecules_or_duplicate_sequences_do_not_certify_damage(self):
        _, reads, profile = self.fixture()
        for ids in ([0,1,0], None):
            inputs = reads if ids else [reads[0], reads[1], Read('duplicate', reads[0].sequence, reads[0].qualities)]
            pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs), ids)
            result, audit = join(pool, profile)
            self.assertEqual(audit['joins'], 0)
            self.assertIs(result, pool)

    def test_internal_variant_and_zero_profile_abstain(self):
        reference, reads, profile = self.fixture()
        for inputs, rates in ((reads, DamageProfile((), ())),
            ([reads[0], Read('target', reference[60:70] + ('A' if reference[70]!='A' else 'G') + reference[71:160], (35,)*100), reads[2]], profile)):
            pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
            self.assertEqual(join(pool, rates)[1]['joins'], 0)

    def test_competing_target_contexts_are_preserved(self):
        _, reads, profile = self.fixture()
        alternate = Read('alternate', reads[1].sequence[:-1] + ('A' if reads[1].sequence[-1]!='A' else 'C'), (35,)*100)
        inputs = [*reads, alternate]
        pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
        result, audit = join(pool, profile)
        self.assertEqual(audit['joins'], 0)
        self.assertIs(result, pool)
        self.assertGreater(audit['counts'].get('competing_ends', 0), 0)

    def test_two_joins_compose_one_consistent_path_and_raw_offsets(self):
        reference, reads, profile = self.fixture()
        reference = reference[:120] + 'C' + reference[121:]
        inputs = [Read('source', reference[:110], (35,)*110),
                  Read('middle', 'T'+reference[61:160], (35,)*100),
                  Read('end', 'T'+reference[121:], (35,)*60),
                  Read('first_donor', reference[30:105], (35,)*75),
                  Read('second_donor', reference[90:145], (35,)*55)]
        pool, _ = evidence_pool(inputs, assemble_exact_unitigs(inputs))
        result, audit = join(pool, profile)
        self.assertEqual(audit['joins'], 2)
        self.assertEqual(len(result.derived), 1)
        self.assertEqual(result.derived[0].current.sequence,
                         min(reference, reverse_complement(reference)))
        self.assertEqual(len(result.provenance_placements[0]), len(inputs))
        self.assertEqual(len(result.derived[0].raw_placements), len(inputs))


if __name__ == '__main__':
    unittest.main()
