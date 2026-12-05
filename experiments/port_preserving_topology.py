"""Normalize certified views without inventing graph entrances or exits.

Positions are 0-based. A local port certificate is not proof of genomic origin.
"""
from collections import defaultdict
from dataclasses import replace

from anvaya.exact_string_graph import (EvidencePlacement, _containments,
    _transitive_reduction, _unitigs)
from anvaya.sequences import reverse_complement
from evidence_topology_normalization import _compose, _veto
from quality_overlap_graph import assemble as provisional

SETTINGS = dict(proposal='quality_overlap_graph_frozen_20261012',
                opposing_quality=20,passes=1,minimum_overlap=30,
                contraction='incident_ports_and_branch_multiplicity',new_edges=False)


def _contract_view(original,sequences):
    edges,incoming,outgoing = {},defaultdict(list),defaultdict(list)
    for e in original.candidate_edges:
        left = reverse_complement(sequences[e.source[0]]) if e.source[1] else sequences[e.source[0]]
        right = reverse_complement(sequences[e.target[0]]) if e.target[1] else sequences[e.target[0]]
        if left[-e.overlap:] != right[:e.overlap]:
            continue
        edge = replace(e,corrections=())
        edges[e.source,e.target] = edge
        incoming[e.target].append(edge)
        outgoing[e.source].append(edge)

    def interchangeable(child,parent,reverse,offset):
        parent_node = (parent,reverse)
        displacement = len(sequences[parent])-offset-len(sequences[child]) if reverse else offset
        for e in incoming[child,False]:
            # A parallel route is still an origin alternative. Removing it can
            # make an existing possible walk appear uniquely unbranched.
            if len(outgoing[e.source]) > 1:
                return False
            substitute = edges.get((e.source,parent_node))
            if substitute is None or substitute.shift != e.shift-displacement:
                return False
        for e in outgoing[child,False]:
            if len(incoming[e.target]) > 1:
                return False
            substitute = edges.get((parent_node,e.target))
            if substitute is None or substitute.shift != e.shift+displacement:
                return False
        return True

    contained = _containments(sequences)
    removed = {child for child,parents in contained.items()
               if all(interchangeable(child,*parent) for parent in parents)}
    surviving = [i for i in range(len(sequences)) if i not in removed]
    renumber = {old:new for new,old in enumerate(surviving)}
    topology = tuple(sequences[i] for i in surviving)
    placements = []
    for child in range(len(sequences)):
        parents = [(child,False,0)] if child not in removed else [p for p in sorted(contained[child]) if p[0] not in removed]
        if not parents:
            raise ValueError('contracted view has no surviving parent')
        placements.extend(EvidencePlacement(child,renumber[parent],reverse,offset) for parent,reverse,offset in parents)
    projected = {}
    for edge in edges.values():
        if edge.source[0] in renumber and edge.target[0] in renumber:
            e = replace(edge,source=(renumber[edge.source[0]],edge.source[1]),target=(renumber[edge.target[0]],edge.target[1]))
            projected[e.source,e.target] = e
    reduced = _transitive_reduction(projected,topology)
    graph = replace(original,topology_sequences=topology,
        candidate_edges=tuple(sorted(projected.values(),key=lambda e:(e.source,e.target))),
        reduced_edges=tuple(sorted(reduced.values(),key=lambda e:(e.source,e.target))),
        unitigs=_unitigs(topology,reduced),evidence_placements=tuple(placements),contained_groups=len(removed))
    return graph,dict(containable_nodes=len(contained),contracted_nodes=len(removed),
                      retained_for_ports=sorted(set(contained)-removed))


def normalize(reads,molecule_ids=None):
    snapshot = tuple(reads)
    original,proposal = provisional(reads,molecule_ids)
    blocked,counts = _veto(reads,original)
    rendered = [list(s) for s in original.topology_sequences]
    calls = []
    for call in proposal['layout_calls']:
        if call['node'] not in blocked:
            rendered[call['node']][call['position_0based']] = call['after']
            calls.append(call)
    view,contractions = _contract_view(original,tuple(''.join(s) for s in rendered))
    graph = _compose(reads,original,view)
    assert tuple(reads) == snapshot
    return graph,dict(settings=SETTINGS,counts=dict(counts,retained_cells=len(calls),
        vetoed_cells=len(proposal['layout_calls'])-len(calls),**contractions),
        proposal_audit=proposal,retained_calls=calls,after_contigs=len(graph.unitigs))
