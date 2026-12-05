"""Generated controls; genomic intervals and raw positions are 0-based."""
from pathlib import Path
from dataclasses import replace
import random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'experiments'))
from quality_overlap_graph import _call, _spelling_calls, anchors, assemble, compatibility, make_index, placements
from anvaya.exact_string_graph import ExactEdge, _mirror, assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def fixture():
    reference = ''.join(random.Random(2026101206).choices('ACGT',k=200))
    intervals = ((0,100),(50,150),(60,135),(70,140))
    reads = [Read(str(i),reference[a:b],(35,)*(b-a)) for i,(a,b) in enumerate(intervals)]
    bases,quality = list(reads[0].sequence),list(reads[0].qualities)
    bases[80] = next(b for b in 'ACGT' if b != bases[80])
    quality[80] = 10
    reads[0] = Read('0',''.join(bases),tuple(quality))
    return reference,reads


def exhaustive(source,reads):
    """No anchors/index: enumerate all offsets and compare every aligned base.

    Fixtures use Q10/Q35, whose one-error conditional pair posterior is >.99.
    Posterior boundary controls are tested separately.
    """
    result = {}
    for i,read in enumerate(reads):
        for reverse in (False,True):
            seq = reverse_complement(read.sequence) if reverse else read.sequence
            qs = tuple(reversed(read.qualities)) if reverse else read.qualities
            for offset in range(30-len(seq),len(source.sequence)-29):
                mismatches = []
                valid = True
                for p in range(max(0,offset),min(len(source.sequence),offset+len(seq))):
                    a,b = source.sequence[p],seq[p-offset]
                    if a not in 'ACGT' or b not in 'ACGT':
                        valid = False
                        break
                    if a != b:
                        qa,qb = source.qualities[p],qs[p-offset]
                        if qa <= 15 and qb >= 30:
                            mismatches.append((p,b))
                        elif qb <= 15 and qa >= 30:
                            mismatches.append((p,a))
                        else:
                            valid = False
                            break
                if valid and len(mismatches) <= 1:
                    result[i,reverse,offset] = tuple(mismatches)
    return result


class QualityOverlapGraphTests(unittest.TestCase):
    def test_index_matches_exhaustive_variable_length_and_reverse_oracle(self):
        reference,reads = fixture()
        reads += [Read('reverse',reverse_complement(reference[40:105]),(35,)*65),
                  Read('short',reference[75:105],(35,)*30)]
        index,bits = make_index(reads)
        for source in reads:
            actual,capped = placements(source,reads,index,bits)
            self.assertFalse(capped)
            self.assertEqual(actual,exhaustive(source,reads))

    def test_one_middle_mismatch_in_minimum_overlap_keeps_15mer_seed(self):
        ref = ''.join(random.Random(2026101206).choices('ACGT',k=60))
        base = next(b for b in 'ACGT' if b != ref[14])
        source = Read('source',ref[:14]+base+ref[15:30],(35,)*14+(10,)+(35,)*15)
        target = Read('target',ref[:30],(35,)*30)
        index,bits = make_index([target])
        actual,capped = placements(source,[target],index,bits)
        self.assertFalse(capped)
        self.assertEqual(actual,exhaustive(source,[target]))
        self.assertEqual(actual[0,False,0],((14,ref[14]),))

    def test_repeated_anchor_occurrences_retain_all_offsets(self):
        source = Read('source','ACGT'*20,(35,)*80)
        reads = [Read('target','ACGT'*10,(35,)*40)]
        index,bits = make_index(reads)
        actual,capped = placements(source,reads,index,bits)
        self.assertFalse(capped)
        self.assertEqual(actual,exhaustive(source,reads))
        self.assertGreater(len(actual),10)

    def test_randomized_index_matches_exhaustive_without_seed_replacement(self):
        rng = random.Random(2026101206)
        for _ in range(8):
            reference = ''.join(rng.choices('ACGT',k=160))
            reads = []
            for i in range(6):
                start,length = rng.randrange(60),rng.randrange(30,100)
                seq,qs = list(reference[start:start+length]),[35]*length
                p = rng.randrange(length)
                seq[p] = next(b for b in 'ACGT' if b != seq[p])
                qs[p] = 10
                if rng.choice((False,True)):
                    seq,qs = list(reverse_complement(''.join(seq))),list(reversed(qs))
                reads.append(Read(str(i),''.join(seq),tuple(qs)))
            index,bits = make_index(reads)
            for source in reads:
                actual,capped = placements(source,reads,index,bits)
                self.assertFalse(capped)
                self.assertEqual(actual,exhaustive(source,reads))

    def test_ambiguous_bases_reset_anchors_and_are_not_matches(self):
        source = Read('source','A'*15+'N'+'C'*15,(35,)*31)
        self.assertEqual([p for _,p,_ in anchors(source.sequence)],[0,16])
        self.assertIsNone(compatibility(source,source,False,0))

    def test_high_quality_difference_two_errors_and_pair_posterior_veto(self):
        _,reads = fixture()
        source,target = reads[:2]
        self.assertEqual(compatibility(source,target,False,50)[0][0],80)
        high = Read(source.name,source.sequence,(35,)*100)
        self.assertIsNone(compatibility(high,target,False,50))
        # Q15 vs Q30 is below the frozen conditional .99 pair threshold.
        qs = list(source.qualities)
        qs[80] = 15
        self.assertIsNone(compatibility(Read('q15',source.sequence,tuple(qs)),Read('q30',target.sequence,(30,)*100),False,50))
        seq,qs = list(source.sequence),list(source.qualities)
        seq[85] = next(b for b in 'ACGT' if b != seq[85])
        qs[85] = 10
        self.assertIsNone(compatibility(Read('two',''.join(seq),tuple(qs)),target,False,50))

    def check_raw(self,reads,graph):
        pool,audit = evidence_pool(reads,graph)
        self.assertEqual(audit['missing_raw_reads'],0)
        self.assertEqual(tuple(r.raw for r in pool.records),tuple(reads))
        self.assertEqual({p.read_index for ps in pool.provenance_placements for p in ps},set(range(len(reads))))
        for record,ps in zip(pool.derived,pool.provenance_placements,strict=True):
            for p in ps:
                raw = reads[p.read_index]
                self.assertEqual((p.read_start,p.read_stop),(0,len(raw.sequence)))
                self.assertTrue(0 <= p.offset <= len(record.current.sequence)-len(raw.sequence))
        return pool

    def test_joint_raw_witnesses_certify_correct_extension_without_raw_edits(self):
        reference,reads = fixture()
        snapshot = tuple(reads)
        original = assemble_exact_unitigs(reads)
        graph,audit = assemble(reads)
        self.assertEqual(tuple(reads),snapshot)
        self.assertEqual(audit['before_contigs'],2)
        self.assertEqual(audit['after_contigs'],1)
        self.assertEqual(graph.unitigs[0].sequence,min(reference[:150],reverse_complement(reference[:150])))
        self.assertEqual(graph.topology_sequences,original.topology_sequences)
        self.assertEqual(graph.evidence_placements,original.evidence_placements)
        self.assertEqual(audit['counts']['ordinary_physical_edges'],1)
        self.assertEqual(audit['counts']['certified_rendered_bases'],1)
        pool = self.check_raw(reads,graph)
        self.assertEqual([r.sequence for r in project_raw_consensus(pool,DamageProfile((),()))[0]],
                         [u.sequence for u in graph.unitigs])

    def test_reverse_complement_and_input_order_preserve_sequence(self):
        reference,reads = fixture()
        for inputs in (list(reversed(reads)),[Read(r.name,reverse_complement(r.sequence),tuple(reversed(r.qualities))) for r in reads]):
            graph,audit = assemble(inputs)
            self.assertEqual(audit['after_contigs'],1)
            self.assertEqual(graph.unitigs[0].sequence,min(reference[:150],reverse_complement(reference[:150])))
            self.check_raw(inputs,graph)

    def test_transitive_reduction_preserves_certified_chain_spelling(self):
        reference,reads = fixture()
        inputs = [*reads,Read('third',reference[70:170],(35,)*100)]
        graph,audit = assemble(inputs)
        self.assertEqual(audit['counts']['ordinary_physical_edges'],2)
        self.assertEqual(len(graph.candidate_edges),6)
        self.assertEqual(len(graph.reduced_edges),4)
        self.assertEqual(len(graph.unitigs),1)
        self.assertEqual(graph.unitigs[0].sequence,min(reference[:170],reverse_complement(reference[:170])))
        self.check_raw(inputs,graph)

    def test_multi_placement_witness_does_not_supply_third_molecule(self):
        reference,reads = fixture()
        index,bits = make_index(reads)
        passing,_ = placements(reads[0],reads,index,bits)
        self.assertTrue(_call(reads,list(range(4)),passing,80,reference[80])[0])
        passing[3,False,71] = ()
        self.assertEqual(_call(reads,list(range(4)),passing,80,reference[80]),
                         (False,'insufficient_independent_support'))

    def test_conflicting_coordinates_and_calls_fall_back_to_original_context(self):
        reference,reads = fixture()
        sequences = tuple(r.sequence for r in reads[:2])
        qualities = tuple(r.qualities for r in reads[:2])
        edge = ExactEdge((0,False),(1,False),50,50,((80,reference[80]),))
        for other in (replace(edge,shift=51,overlap=49),
                      replace(edge,corrections=((80,reads[0].sequence[80]),))):
            edges = {0:edge,1:_mirror(edge,sequences),2:other}
            rendered,calls,bad = _spelling_calls(sequences,qualities,edges,{0,1,2})
            self.assertEqual(rendered,sequences)
            self.assertEqual(calls,{})
            self.assertEqual(bad,{0,1})

    def test_insufficient_ids_duplicate_strings_and_high_quality_opposition_abstain(self):
        _,reads = fixture()
        high = Read('opposing',reads[0].sequence,(35,)*100)
        cases = ((reads[:3],None),(reads,[0,1,1,1]),
                 ([reads[0],reads[1],Read('copy',reads[1].sequence,reads[1].qualities),Read('mirror',reverse_complement(reads[1].sequence),reads[1].qualities)],None),
                 ([*reads,high],None))
        for inputs,ids in cases:
            graph,audit = assemble(inputs,ids)
            self.assertEqual(audit['counts']['ordinary_physical_edges'],0)
            self.assertEqual(graph.unitigs,assemble_exact_unitigs(inputs).unitigs)
            self.check_raw(inputs,graph)

    def test_occurrence_cap_abstains_instead_of_claiming_complete_search(self):
        _,reads = fixture()
        inputs = [*reads,*[Read('copy'+str(i),reads[1].sequence,reads[1].qualities) for i in range(101)]]
        graph,audit = assemble(inputs)
        self.assertGreater(audit['counts']['capped_queries'],0)
        self.assertEqual(audit['counts']['ordinary_physical_edges'],0)
        self.assertEqual(graph.unitigs,assemble_exact_unitigs(inputs).unitigs)
        self.check_raw(inputs,graph)

    def test_empty_input_and_missing_qualities(self):
        with self.assertRaisesRegex(ValueError,'at least one read'):
            assemble([])
        with self.assertRaisesRegex(ValueError,'original complete qualities'):
            assemble([Read('missing','ACGT'*10)])


if __name__ == '__main__':
    unittest.main()
