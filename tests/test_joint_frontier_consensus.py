"""Generated joint-context controls; physical positions are 0-based."""
from dataclasses import replace
from pathlib import Path
import random
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'experiments'))
from joint_frontier_consensus import _columns, _enough, extend
from supported_unitig_joins import join
from test_ordered_unitig_extensions import fixture
from anvaya.exact_string_graph import ExactEdge, UnitigEvidencePool, assemble_exact_unitigs, evidence_pool
from anvaya.overlap_progressive import ProgressiveSequencePool
from anvaya.raw_consensus import DamageProfile, RawPlacement, project_raw_consensus
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def clean_pool():
    reference = ''.join(random.Random(2026101205).choices('ACGT', k=180))
    intervals = [(0,110),(60,150),(70,160),(30,105),(65,135)]
    reads = [Read(str(i),reference[a:b],(35,)*(b-a)) for i,(a,b) in enumerate(intervals)]
    records = ProgressiveSequencePool.from_reads(reads).records
    # A saved topology snapshot with contained donors on the two parents. The
    # exact graph itself may already collapse this deliberately clean control.
    placements = ((RawPlacement(0,0,False,0,110),RawPlacement(3,30,False,0,75)),
                  (RawPlacement(1,0,False,0,90),RawPlacement(4,5,False,0,70)),
                  (RawPlacement(2,0,False,0,90),))
    derived = tuple(replace(r,raw_placements=placements[i]) for i,r in enumerate(records[:3]))
    return reference, reads, UnitigEvidencePool(records,derived,placements)


class JointFrontierConsensusTests(unittest.TestCase):
    def check_evidence(self, before, after):
        self.assertIs(after.records,before.records)
        self.assertEqual({p.read_index for ps in after.provenance_placements for p in ps},
                         {p.read_index for ps in before.provenance_placements for p in ps})
        for record, placements in zip(after.derived,after.provenance_placements,strict=True):
            for p in placements:
                raw = after.records[p.read_index].raw
                self.assertTrue(0 <= p.offset <= len(record.current.sequence)-len(raw.sequence))

    def test_clean_fork_has_one_owner_and_reduces_duplicate_output(self):
        reference, reads, pool = clean_pool()
        result,audit = extend(pool,DamageProfile((),()))
        self.assertEqual(audit['coalesced_contexts'],1)
        self.assertEqual(len(result.derived),1)
        self.assertEqual(result.derived[0].current.sequence,min(reference[:160],reverse_complement(reference[:160])))
        self.assertLess(audit['after_bases'],audit['before_bases'])
        self.assertEqual(len(result.provenance_placements[0]),len(reads))
        self.check_evidence(pool,result)

    def test_indexed_damage_fork_calls_only_terminal_conflicts(self):
        reference,reads,profile = fixture()
        pool,_ = evidence_pool(reads,assemble_exact_unitigs(reads))
        baseline,old = join(pool,profile)
        self.assertEqual(old['joins'],0)
        result,audit = extend(baseline,profile)
        self.assertEqual(audit['coalesced_contexts'],1)
        self.assertEqual(audit['contexts'][0]['corrected_columns'],2)
        self.assertEqual(result.derived[0].current.sequence,min(reference[:160],reverse_complement(reference[:160])))
        self.check_evidence(pool,result)
        self.assertEqual([r.sequence for r in project_raw_consensus(result,profile)[0]],
                         [r.current.sequence for r in result.derived])

    def test_indexed_reverse_complements_and_input_order(self):
        reference,reads,profile = fixture()
        expected = min(reference[:160],reverse_complement(reference[:160]))
        for inputs in (list(reversed(reads)),[Read(r.name,reverse_complement(r.sequence),tuple(reversed(r.qualities)))
                                            for r in reversed(reads)]):
            pool,_ = evidence_pool(inputs,assemble_exact_unitigs(inputs))
            result,audit = extend(pool,profile)
            self.assertEqual(audit['coalesced_contexts'],1)
            self.assertEqual(result.derived[0].current.sequence,expected)
            self.check_evidence(pool,result)

    def test_zero_profile_duplicate_ids_and_low_quality_abstain(self):
        _,reads,profile = fixture()
        cases = [(reads,None,DamageProfile((),())),(reads,[0,1,2,0,1],profile),
                 ([Read(r.name,r.sequence,(10,)*len(r.sequence)) for r in reads],None,profile)]
        for inputs,ids,rates in cases:
            pool,_ = evidence_pool(inputs,assemble_exact_unitigs(inputs),ids)
            result,audit = extend(pool,rates)
            self.assertIs(result,pool)
            self.assertEqual(audit['coalesced_contexts'],0)

    def test_internal_variant_and_divergent_tail_retain_parents(self):
        _,reads,profile = fixture()
        for position in (30,89):
            bases = list(reads[2].sequence)
            bases[position] = next(b for b in 'ACGT' if b != bases[position])
            inputs = [*reads,Read('alternate',''.join(bases),(35,)*90)]
            pool,_ = evidence_pool(inputs,assemble_exact_unitigs(inputs))
            result,audit = extend(pool,profile)
            self.assertIs(result,pool)
            self.assertEqual(audit['coalesced_contexts'],0)
            self.check_evidence(pool,result)

    def test_alternative_offsets_and_capped_search_retain_whole_context(self):
        _,_,pool = clean_pool()
        edges = {0:ExactEdge((0,False),(1,False),60,50),1:ExactEdge((0,False),(2,False),70,40),
                 2:ExactEdge((0,False),(1,False),61,49)}
        for blocked in (set(),{0}):
            with patch('joint_frontier_consensus._discover',return_value=(edges,{},blocked,{})):
                result,audit = extend(pool,DamageProfile((),()))
            self.assertIs(result,pool)
            self.assertEqual(audit['coalesced_contexts'],0)
            self.assertGreater(audit['counts'].get('capped_context' if blocked else 'inconsistent_context',0),0)

    def test_context_bound_is_enforced_without_partial_replacement(self):
        _,_,pool = clean_pool()
        edges = {0:ExactEdge((0,False),(1,False),60,50),1:ExactEdge((0,False),(2,False),10001,40)}
        with patch('joint_frontier_consensus._discover',return_value=(edges,{},set(),{})):
            result,audit = extend(pool,DamageProfile((),()))
        self.assertIs(result,pool)
        self.assertEqual(audit['counts']['context_limit'],1)

    def test_same_molecule_duplicates_and_conflicts_are_not_extra_votes(self):
        _,_,pool = clean_pool()
        records = tuple(replace(r,molecule_id=0) for r in pool.records)
        changed = replace(pool,records=records)
        columns = _columns(changed,{0:(0,False),1:(60,False),2:(70,False),3:(30,False),4:(65,False)})
        self.assertFalse(_enough(changed,columns[110]))
        # Three different raw positions for the same molecule are ambiguous.
        self.assertEqual(columns[110],[])

    def test_duplicate_strings_and_their_mirrors_do_not_certify_support(self):
        _,_,pool = clean_pool()
        first = pool.records[0]
        mirror = Read('mirror',reverse_complement(first.raw.sequence),tuple(reversed(first.raw.qualities)))
        records = (first,replace(first,index=1,molecule_id=1),replace(first,index=2,molecule_id=2,raw=mirror))
        changed = replace(pool,records=records)
        observations = [(0,0,False,35),(1,0,False,35),(2,len(mirror.sequence)-1,True,35)]
        self.assertFalse(_enough(changed,observations))


if __name__ == '__main__':
    unittest.main()
