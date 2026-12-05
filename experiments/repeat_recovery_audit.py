"""Reproduce the fixed generated repeat failure; origins are evaluator-only.

Every coordinate and interval in the report is 0-based, half-open.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.sequences import reverse_complement
from controlled_assembly import score
from evidence_topology_normalization import normalize
from quality_overlap_graph import assemble as provisional
from port_preserving_topology import normalize as preserve_ports
from anvaya.phase_graph import graph_component_coordinates
from phase_first_validation import compare
from variable_length_validation import fixture


def exact_locations(sequence,references):
    """Independent exhaustive whole-sequence matches, including both strands."""
    found = []
    for ref,reference in enumerate(references):
        for reverse in (False,True):
            query = reverse_complement(sequence) if reverse else sequence
            # These references are the fixed 2,400-base generated fixture only.
            for start in range(len(reference)-len(query)+1):
                if reference[start:start+len(query)] == query:
                    found.append(dict(reference=ref,reverse=reverse,start_0based=start,
                                      stop_exclusive=start+len(query)))
    return found


def run():
    refs,reads,origins,events,_ = fixture(199001,'repeat',0,.002,True,2)
    raw = assemble_exact_unitigs(reads)
    proposal,proposal_audit = provisional(reads)
    normalized,audit = normalize(reads)
    fixed,fixed_audit = preserve_ports(reads)
    results,pools = {},{}
    for mode,graph in (('raw_exact',raw),('quality_overlap',proposal),('normalized_topology',normalized),('port_preserving',fixed)):
        pool,placement_audit = evidence_pool(reads,graph)
        assert placement_audit['missing_raw_reads'] == 0
        assert tuple(r.raw for r in pool.records) == tuple(reads)
        pools[mode] = pool
        polished,_ = project_raw_consensus(pool,DamageProfile((),()))
        for stage,sequences in (('layout',None),('consensus',polished)):
            results[mode,stage] = score(pool,refs,origins,sequences,damage_events=events,
                reference_ambiguous_intervals=[(0,400,700),(0,1400,1700)],include_coordinate_states=True)
    old,new = (results[m,'consensus'] for m in ('raw_exact','normalized_topology'))
    new_states = {(s['reference'],s['position_0based']):s['status'] for s in new['nonduplicated_accuracy_coordinate_states']}
    lost = [(s['reference'],s['position_0based']) for s in old['nonduplicated_accuracy_coordinate_states']
            if s['status'] == 'concordant_correct' and new_states.get((s['reference'],s['position_0based'])) != 'concordant_correct']
    contigs = []
    for record,e in zip(pools['normalized_topology'].derived,new['contig_evidence'],strict=True):
        row = dict(e,sequence=record.current.sequence,exact_locations=exact_locations(record.current.sequence,refs))
        row['lost_states_covered_by_exact_oracle'] = sum(any(m['reference'] == ref and m['start_0based'] <= p < m['stop_exclusive']
            for m in row['exact_locations']) for ref,p in lost)
        contigs.append(row)
    fixed_contigs = [dict(contig_id=e['contig_id'],length=e['length'],category=e['sequence_category'],
                          exact_locations=exact_locations(r.current.sequence,refs))
        for r,e in zip(pools['port_preserving'].derived,results['port_preserving','consensus']['contig_evidence'],strict=True)]
    switches = []
    for c in contigs:
        if c['exact_locations']:
            continue
        candidates = []
        for t in c['transforms']:
            if not t['in_bounds']:
                continue
            ref = reverse_complement(refs[t['reference']]) if t['reverse'] else refs[t['reference']]
            expected = ref[t['start_0based']:t['stop_exclusive']]
            differences = [p for p,(a,b) in enumerate(zip(c['sequence'],expected,strict=True)) if a != b]
            candidates.append((t,ref,differences))
        for a,ref_a,da in candidates:
            for b,ref_b,db in candidates:
                if a == b or not da or not db:
                    continue
                split = da[0]
                if 0 < split < len(c['sequence']) and db[-1] < split:
                    prefix = ref_a[a['start_0based']:a['start_0based']+split]
                    suffix = ref_b[b['start_0based']+split:b['stop_exclusive']]
                    assert prefix+suffix == c['sequence']
                    switches.append(dict(contig_id=c['contig_id'],split_contig_position_0based=split,
                        prefix=dict(reference=a['reference'],reverse=a['reverse'],oriented_start_0based=a['start_0based'],oriented_stop_exclusive=a['start_0based']+split),
                        suffix=dict(reference=b['reference'],reverse=b['reverse'],oriented_start_0based=b['start_0based']+split,oriented_stop_exclusive=b['stop_exclusive']),
                        overlap_of_exact_context=split-db[-1]-1))
    attribution = []
    for ref,p in lost:
        covering = []
        for contig in contigs:
            for t in contig['transforms']:
                if t['reference'] != ref or not t['in_bounds']:
                    continue
                oriented = len(refs[ref])-1-p if t['reverse'] else p
                if t['start_0based'] <= oriented < t['stop_exclusive']:
                    covering.append(dict(contig_id=contig['contig_id'],category=contig['sequence_category'],
                        mismatches=t['mismatches'],contig_position_0based=oriented-t['start_0based']))
        attribution.append(dict(reference=ref,position_0based=p,after_status=new_states.get((ref,p),'absent'),
            reason='incompatible_whole_contig' if covering and all(c['category'] == 'incompatible_candidate_sequences' for c in covering)
                   else 'other_origin_ambiguity',covering_candidates=covering))
    frames = graph_component_coordinates(proposal.topology_sequences,{(e.source,e.target):e for e in proposal.candidate_edges})
    components = {n.node_index:(i,n.reverse,n.offset,c.consistent) for i,c in enumerate(frames) for n in c.placements}
    rendering = [list(s) for s in proposal.topology_sequences]
    for call in proposal_audit['layout_calls']:
        rendering[call['node']][call['position_0based']] = call['after']
    rendered = tuple(''.join(s) for s in rendering)
    call_truth = []
    for call in proposal_audit['layout_calls']:
        for placement in proposal.evidence_placements:
            if placement.topology_node != call['node'] or placement.offset != 0:
                continue
            read = reads[placement.raw_index]
            if len(read.sequence) != len(rendered[call['node']]):
                continue
            ref,start,stop,reverse = origins[placement.raw_index]
            expected = refs[ref][start:stop]
            if reverse != placement.reverse:
                expected = reverse_complement(expected)
            call_truth.append(dict(node=call['node'],position_0based=call['position_0based'],read_index=placement.raw_index,
                after=call['after'],expected=expected[call['position_0based']],correct=call['after'] == expected[call['position_0based']]))
    contraction_relations = []
    for i,s in enumerate(rendered):
        for j,parent in enumerate(rendered):
            if len(s) >= len(parent):
                continue
            for reverse in (False,True):
                view = reverse_complement(s) if reverse else s
                start = parent.find(view)
                while start >= 0:
                    contraction_relations.append(dict(child=i,parent=j,reverse=reverse,offset=start,
                        child_frame=components[i],parent_frame=components[j],
                        original_child=proposal.topology_sequences[i],rendered_child=s,parent_sequence=parent))
                    start = parent.find(view,start+1)
    return dict(seed=199001,panel='repeat',coverage=2,damage=0,error=.002,
        raw_read_count=len(reads),lost_coordinate_attribution=attribution,
        reference_switch_witnesses=switches,
        lost_coordinate_reasons=dict(Counter(s['reason'] for s in attribution)),
        raw_ancestry={mode:dict(raw_records=len(pool.records),raw_ids_with_ancestry=len({p.read_index for ps in pool.provenance_placements for p in ps}),
            non_full_raw_intervals=sum((p.read_start,p.read_stop) != (0,len(reads[p.read_index].sequence)) for ps in pool.provenance_placements for p in ps))
            for mode,pool in pools.items()},
        comparisons={stage:compare(results['raw_exact',stage],results['normalized_topology',stage]) for stage in ('layout','consensus')},
        lost_state_count=len(lost),lost_state_statuses=dict(Counter(new_states.get(p,'absent') for p in lost)),
        exact_sequence_recovered_lost_states=sum(any(any(m['reference'] == ref and m['start_0based'] <= p < m['stop_exclusive']
            for m in c['exact_locations']) for c in contigs) for ref,p in lost),
        proposal_comparison=compare(results['raw_exact','consensus'],results['quality_overlap','consensus']),
        proposal_metrics={k:results['quality_overlap','consensus'][k] for k in ('n50','contigs','resolved_unique_reference_bases')},
        proposal_contigs=[dict(e,exact_locations=exact_locations(r.current.sequence,refs))
            for r,e in zip(pools['quality_overlap'].derived,results['quality_overlap','consensus']['contig_evidence'],strict=True)],
        contraction_relations=contraction_relations,
        call_truth=call_truth,
        fixed_comparisons={stage:compare(results['raw_exact',stage],results['port_preserving',stage]) for stage in ('layout','consensus')},
        fixed_exact_sequence_recovered_old_lost_states=sum(any(any(m['reference'] == ref and m['start_0based'] <= p < m['stop_exclusive']
            for m in c['exact_locations']) for c in fixed_contigs) for ref,p in lost),
        fixed_audit=fixed_audit,fixed_contigs=fixed_contigs,
        normalization_audit=audit,normalized_contigs=contigs)


if __name__ == '__main__':
    paths = [Path(__file__),Path('experiments/controlled_assembly.py'),Path('experiments/evidence_topology_normalization.py'),
             Path('experiments/port_preserving_topology.py')]
    report = run()
    report['source_sha256'] = {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    print(json.dumps(report,indent=2))
