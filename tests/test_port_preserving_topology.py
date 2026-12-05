"""Fixed repeat-recovery requirement; all intervals are 0-based, half-open."""
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'experiments'))
from port_preserving_topology import _contract_view, normalize
from repeat_recovery_audit import exact_locations
from anvaya.exact_string_graph import (EvidencePlacement, ExactEdge, ExactStringGraph,
    _mirror, _unitigs, assemble_exact_unitigs, evidence_pool)
from anvaya.reads import Read
from anvaya.sequences import reverse_complement
from evidence_topology_normalization import _compose
from test_quality_overlap_graph import fixture as supported_fixture
from controlled_assembly import score
from phase_first_validation import compare
from variable_length_validation import fixture


class PortPreservingTopologyTests(unittest.TestCase):
    def graph(self,sequences,edges):
        pairs = [e for edge in edges for e in (edge,_mirror(edge,sequences))]
        directed = {(e.source,e.target):e for e in pairs}
        return ExactStringGraph(sequences,tuple(pairs),tuple(pairs),_unitigs(sequences,directed),
            tuple(EvidencePlacement(i,i,False,0) for i in range(len(sequences))),0,0)

    def walks(self,graph):
        """Small exhaustive oracle of bounded spelled walks, both strands."""
        out = {}
        for e in graph.candidate_edges:
            out.setdefault(e.source,[]).append(e)
        result = set()
        def visit(node,sequence,seen):
            result.add(sequence)
            for e in out.get(node,[]):
                if e.target not in seen:
                    target = graph.topology_sequences[e.target[0]]
                    if e.target[1]:
                        target = reverse_complement(target)
                    self.assertEqual(sequence[-e.overlap:],target[:e.overlap])
                    visit(e.target,sequence+target[e.overlap:],seen|{e.target})
        for i,seq in enumerate(graph.topology_sequences):
            for reverse in (False,True):
                visit((i,reverse),reverse_complement(seq) if reverse else seq,{(i,reverse)})
        return result

    def test_frozen_repeat_retains_correct_coordinates_and_has_no_long_chimera(self):
        refs,reads,origins,events,_ = fixture(199001,'repeat',0,.002,True,2)
        raw,_ = evidence_pool(reads,assemble_exact_unitigs(reads))
        graph,audit = normalize(reads)
        pool,placements = evidence_pool(reads,graph)
        self.assertEqual(placements['missing_raw_reads'],0)
        self.assertEqual(tuple(r.raw for r in pool.records),tuple(reads))
        before,after = [score(p,refs,origins,damage_events=events,
            reference_ambiguous_intervals=[(0,400,700),(0,1400,1700)],include_coordinate_states=True) for p in (raw,pool)]
        self.assertEqual(compare(before,after),dict(lost_correct_coordinates=0,
            new_discordant_coordinates=0,new_incorrect_coordinates=0,extra_mosaic_contigs=0))
        # These reference/error-free long fragments cannot become a 652-base
        # repeat-copy switch. Private reference truth never enters normalize().
        for r in pool.derived:
            if len(r.current.sequence) >= 300:
                self.assertTrue(exact_locations(r.current.sequence,refs))

    def test_missing_ports_cannot_bridge_two_repeat_copies(self):
        rng = random.Random(2026101501)
        left_a,left_b,repeat,right_a,right_b = [''.join(rng.choices('ACGT',k=n)) for n in (40,40,100,40,40)]
        sequences = (left_b+repeat[:60],repeat[20:80],repeat[10:90],repeat[50:]+right_a)
        before = self.graph(sequences,[ExactEdge((0,False),(1,False),60,40),
                                     ExactEdge((2,False),(3,False),40,40)])
        after,audit = _contract_view(before,sequences)
        self.assertEqual(audit['contracted_nodes'],0)
        self.assertEqual(audit['retained_for_ports'],[1])
        self.assertLessEqual(self.walks(after),self.walks(before))
        for u in after.unitigs:
            self.assertTrue(exact_locations(u.sequence,[left_a+repeat+right_a,left_b+repeat+right_b]))

    def test_matching_ports_must_still_preserve_parallel_branch_states(self):
        rng = random.Random(2026101501)
        repeat = ''.join(rng.choices('ACGT',k=100))
        left,right = ''.join(rng.choices('ACGT',k=40)),''.join(rng.choices('ACGT',k=40))
        sequences = (left+repeat[:60],repeat[20:80],repeat[10:90],repeat[50:]+right)
        edges = [ExactEdge((0,False),(1,False),60,40),ExactEdge((0,False),(2,False),50,50),
                 ExactEdge((1,False),(3,False),30,30),ExactEdge((2,False),(3,False),40,40)]
        before = self.graph(sequences,edges)
        after,audit = _contract_view(before,sequences)
        self.assertEqual(audit['contracted_nodes'],0)
        self.assertEqual(audit['retained_for_ports'],[1])
        self.assertEqual(after.topology_sequences,sequences)
        self.assertLessEqual(self.walks(after),self.walks(before))

    def test_isolated_redundant_view_contracts_with_all_original_raw_intervals(self):
        reference = ''.join(random.Random(2026101501).choices('ACGT',k=150))
        sequences = (reference,reference[20:80])
        original = self.graph(sequences,[])
        view,audit = _contract_view(original,sequences)
        self.assertEqual(audit['contracted_nodes'],1)
        self.assertLessEqual(self.walks(view),self.walks(original))
        reads = [Read(str(i),s,(35,)*len(s)) for i,s in enumerate(sequences)]
        graph = _compose(reads,original,view)
        pool,placements = evidence_pool(reads,graph)
        self.assertEqual(placements['missing_raw_reads'],0)
        self.assertEqual(tuple(r.raw for r in pool.records),tuple(reads))
        self.assertEqual({(p.read_index,p.read_start,p.read_stop) for ps in pool.provenance_placements for p in ps},
                         {(0,0,150),(1,0,60)})

    def test_supported_extension_reverse_complement_and_duplicate_ids(self):
        reference,reads = supported_fixture()
        for inputs in (reads,list(reversed(reads)),[Read(r.name,reverse_complement(r.sequence),tuple(reversed(r.qualities))) for r in reads]):
            graph,audit = normalize(inputs)
            self.assertEqual(len(graph.unitigs),1)
            self.assertEqual(graph.unitigs[0].sequence,min(reference[:150],reverse_complement(reference[:150])))
            pool,placements = evidence_pool(inputs,graph)
            self.assertEqual(placements['missing_raw_reads'],0)
            self.assertEqual(tuple(r.raw for r in pool.records),tuple(inputs))
            self.assertEqual(graph.unitigs,_unitigs(graph.topology_sequences,{(e.source,e.target):e for e in graph.reduced_edges}))
        graph,audit = normalize(reads,[0,1,1,1])
        self.assertEqual(audit['counts']['retained_cells'],0)
        self.assertEqual(graph.unitigs,assemble_exact_unitigs(reads).unitigs)


if __name__ == '__main__':
    unittest.main()
