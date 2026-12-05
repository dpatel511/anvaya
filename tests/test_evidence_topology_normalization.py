"""Generated normalization controls; offsets are 0-based, half-open."""
from dataclasses import replace
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'experiments'))
from evidence_topology_normalization import _compose, _veto, normalize
from test_quality_overlap_graph import fixture
from anvaya.exact_string_graph import (EvidencePlacement, ExactEdge, _mirror,
    _unitigs, assemble_exact_unitigs, evidence_pool)
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.reads import Read
from anvaya.sequences import reverse_complement
from variable_length_validation import fixture as development_fixture


class EvidenceTopologyNormalizationTests(unittest.TestCase):
    def check_raw(self,reads,graph):
        pool,audit = evidence_pool(reads,graph)
        self.assertEqual(audit['missing_raw_reads'],0)
        self.assertEqual(tuple(r.raw for r in pool.records),tuple(reads))
        self.assertEqual({p.read_index for ps in pool.provenance_placements for p in ps},set(range(len(reads))))
        for record,ps in zip(pool.derived,pool.provenance_placements,strict=True):
            for p in ps:
                self.assertEqual((p.read_start,p.read_stop),(0,len(reads[p.read_index].sequence)))
                self.assertTrue(0 <= p.offset <= len(record.current.sequence)-p.read_stop)
        # Unlike the stopped prototype, this graph's topology directly spells
        # all unitigs; consumers do not need an external call overlay.
        edges = {(e.source,e.target):e for e in graph.reduced_edges}
        self.assertEqual(graph.unitigs,_unitigs(graph.topology_sequences,edges))
        return pool

    def test_supported_error_is_normalized_and_original_reads_remain_votes(self):
        reference,reads = fixture()
        graph,audit = normalize(reads)
        self.assertEqual(audit['counts']['retained_cells'],1)
        self.assertEqual(audit['counts']['vetoed_cells'],0)
        self.assertEqual(graph.unitigs[0].sequence,min(reference[:150],reverse_complement(reference[:150])))
        pool = self.check_raw(reads,graph)
        self.assertEqual([r.sequence for r in project_raw_consensus(pool,DamageProfile((),()))[0]],
                         [u.sequence for u in graph.unitigs])

    def test_reverse_complements_and_input_order_preserve_spelling_and_raw(self):
        reference,reads = fixture()
        for inputs in (list(reversed(reads)),[Read(r.name,reverse_complement(r.sequence),tuple(reversed(r.qualities))) for r in reads]):
            graph,audit = normalize(inputs)
            self.assertEqual(len(graph.unitigs),1)
            self.assertEqual(graph.unitigs[0].sequence,min(reference[:150],reverse_complement(reference[:150])))
            self.check_raw(inputs,graph)

    def test_duplicate_ids_high_quality_variant_and_insufficient_support_abstain(self):
        _,reads = fixture()
        for inputs,ids in ((reads,[0,1,1,1]),(reads[:3],None),
                           ([*reads,Read('variant',reads[0].sequence,(35,)*100)],None)):
            graph,audit = normalize(inputs,ids)
            self.assertEqual(audit['counts']['retained_cells'],0)
            self.assertEqual(graph.unitigs,assemble_exact_unitigs(inputs).unitigs)
            self.check_raw(inputs,graph)

    def test_ambiguous_containment_parents_remain_all_ancestry_and_no_extra_vote(self):
        rng = random.Random(2026101206)
        left,shared,right = [''.join(rng.choices('ACGT',k=n)) for n in (55,45,55)]
        reads = [Read('a',left+shared+'G'*15,(35,)*115),
                 Read('b','C'*15+shared+right,(35,)*115),Read('shared',shared,(35,)*45)]
        old = assemble_exact_unitigs(reads)
        self.assertEqual(sum(p.raw_index == 2 for p in old.evidence_placements),2)
        graph,_ = normalize(reads)
        self.assertEqual(graph.evidence_placements,old.evidence_placements)
        pool = self.check_raw(reads,graph)
        self.assertEqual(sum(p.read_index == 2 for ps in pool.provenance_placements for p in ps),2)
        self.assertEqual(sum(p.read_index == 2 for r in pool.derived for p in r.raw_placements),0)

    def test_contained_original_composes_through_reversed_new_parent(self):
        _,reads = fixture()
        old = assemble_exact_unitigs(reads)
        # Compose a view relation with an explicit reversed parent independent
        # of proposal discovery, covering the offset algebra directly.
        base = old.topology_sequences[0]
        child = reverse_complement(base[17:52])
        parent = Read('parent','A'*9+reverse_complement(base)+'G'*11,(35,)*120)
        original = replace(old,topology_sequences=(base,),
            evidence_placements=(EvidencePlacement(0,0,True,17),EvidencePlacement(1,0,False,0)))
        inner = assemble_exact_unitigs([parent])
        # Force opposite orientation to the old canonical frame; other graph
        # fields are unused by composition in this algebra control.
        inner = replace(inner,topology_sequences=(parent.sequence,),
                        evidence_placements=(EvidencePlacement(0,0,True,9),))
        result = _compose([Read('child',child,(35,)*35),Read('raw',base,(35,)*100)],original,inner)
        self.assertEqual(result.evidence_placements,(EvidencePlacement(0,0,False,57),EvidencePlacement(1,0,True,9)))

    def test_opposing_contained_raw_allele_vetoes_entire_context(self):
        reference,_ = fixture()
        seq0,seq1 = reference[:100],reference[50:150]
        changed = list(reference[60:135])
        changed[35] = next(b for b in 'ACGT' if b != changed[35])
        reads = [Read('a',seq0,(35,)*100),Read('b',seq1,(35,)*100),
                 Read('opposing-contained',''.join(changed),(35,)*75)]
        graph = assemble_exact_unitigs(reads[:2])
        edge = ExactEdge((0,False),(1,False),50,50)
        # Draw the whole aligned context directly: the high-quality minor
        # allele is outside any proposed error site and is contained evidence.
        graph = replace(graph,topology_sequences=(seq0,seq1),
            candidate_edges=(edge,_mirror(edge,(seq0,seq1))),
            evidence_placements=(EvidencePlacement(0,0,False,0),EvidencePlacement(1,1,False,0),EvidencePlacement(2,1,False,10)))
        blocked,counts = _veto(reads,graph)
        self.assertEqual(blocked,{0,1})
        self.assertEqual(counts['opposing_raw_allele_components'],1)
        reversed_reads = [Read(r.name,reverse_complement(r.sequence),tuple(reversed(r.qualities))) for r in reads]
        reversed_graph = replace(graph,evidence_placements=tuple(replace(p,reverse=True) for p in graph.evidence_placements))
        self.assertEqual(_veto(reversed_reads,reversed_graph),(blocked,counts))

    def test_retained_first_failure_contracts_all_six_redundant_view_nodes(self):
        _,reads,_,_,_ = development_fixture(199001,'unique',0,.002,True,5)
        graph,audit = normalize(reads)
        self.assertEqual(audit['counts']['retained_cells'],9)
        self.assertEqual(audit['counts']['original_topology_nodes'],55)
        self.assertEqual(audit['counts']['normalized_topology_nodes'],49)
        self.check_raw(reads,graph)


if __name__ == '__main__':
    unittest.main()
