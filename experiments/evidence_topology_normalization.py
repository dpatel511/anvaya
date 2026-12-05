"""One frozen quality-view normalization; raw evidence never becomes a view.

Positions are 0-based. No profile, reference, iterative calls or strain labels.
"""
from collections import Counter, defaultdict
from dataclasses import replace

from anvaya.exact_string_graph import EvidencePlacement, assemble_exact_unitigs
from anvaya.phase_graph import graph_component_coordinates
from anvaya.reads import Read
from anvaya.sequences import reverse_complement
from quality_overlap_graph import assemble as provisional

SETTINGS = dict(proposal='quality_overlap_graph_frozen_20261012',
                opposing_quality=20, passes=1, minimum_overlap=30,
                normalization='exact_view_all_ancestry', strain_assignment=False)


def _veto(reads,graph):
    """Any opposing high-Q original allele vetoes calls in its whole context."""
    raw_by_node = defaultdict(list)
    for p in graph.evidence_placements:
        raw_by_node[p.topology_node].append(p)
    edges = {(e.source,e.target):e for e in graph.candidate_edges}
    blocked,counts = set(),Counter()
    for component in graph_component_coordinates(graph.topology_sequences,edges):
        if not component.consistent:
            blocked.update(component.physical_nodes)
            counts['coordinate_conflicting_components'] += 1
            continue
        alleles = {}
        conflict = False
        for node in component.placements:
            for placement in raw_by_node[node.node_index]:
                read = reads[placement.raw_index]
                reverse = node.reverse != placement.reverse
                offset = node.offset + (len(graph.topology_sequences[node.node_index])-placement.offset-len(read.sequence)
                                        if node.reverse else placement.offset)
                for p,(base,q) in enumerate(zip(read.sequence,read.qualities,strict=True)):
                    if q < 20 or base not in 'ACGT':
                        continue
                    position = offset+(len(read.sequence)-1-p if reverse else p)
                    base = reverse_complement(base) if reverse else base
                    if position in alleles and alleles[position] != base:
                        conflict = True
                    alleles[position] = base
        if conflict:
            blocked.update(component.physical_nodes)
            counts['opposing_raw_allele_components'] += 1
    return blocked,dict(counts)


def _compose(reads,original,normalized):
    """Compose all raw-to-old-node x old-node-to-new-parent relations."""
    by_old = defaultdict(list)
    for p in normalized.evidence_placements:
        by_old[p.raw_index].append(p)
    evidence = set()
    for raw in original.evidence_placements:
        for view in by_old[raw.topology_node]:
            offset = view.offset + (len(original.topology_sequences[raw.topology_node])-raw.offset-len(reads[raw.raw_index].sequence)
                                    if view.reverse else raw.offset)
            evidence.add(EvidencePlacement(raw.raw_index,view.topology_node,
                                          view.reverse != raw.reverse,offset))
    if {p.raw_index for p in evidence} != set(range(len(reads))):
        raise ValueError('topology normalization lost original raw ancestry')
    for p in evidence:
        if not 0 <= p.offset <= len(normalized.topology_sequences[p.topology_node])-len(reads[p.raw_index].sequence):
            raise ValueError('composed original placement outside normalized parent')
    counts = Counter(p.raw_index for p in evidence)
    return replace(normalized,evidence_placements=tuple(sorted(evidence,key=lambda p:(p.raw_index,p.topology_node,p.reverse,p.offset))),
                   contained_groups=original.contained_groups+normalized.contained_groups,
                   ambiguous_evidence_reads=sum(n > 1 for n in counts.values()))


def normalize(reads,molecule_ids=None):
    """Return a spellable graph view with every original ancestry alternative."""
    snapshot = tuple(reads)
    original,proposal = provisional(reads,molecule_ids)
    blocked,counts = _veto(reads,original)
    views = [list(s) for s in original.topology_sequences]
    retained = []
    for call in proposal['layout_calls']:
        if call['node'] in blocked:
            continue
        views[call['node']][call['position_0based']] = call['after']
        retained.append(call)
    topology_reads = [Read(str(i),''.join(s)) for i,s in enumerate(views)]
    normalized = assemble_exact_unitigs(topology_reads)
    graph = _compose(reads,original,normalized)
    assert tuple(reads) == snapshot
    counts.update(retained_cells=len(retained),vetoed_cells=len(proposal['layout_calls'])-len(retained),
                  original_topology_nodes=len(views),normalized_topology_nodes=len(graph.topology_sequences),
                  original_provenance_relations=len(original.evidence_placements),
                  normalized_provenance_relations=len(graph.evidence_placements))
    return graph,dict(settings=SETTINGS,counts=dict(counts),proposal_audit=proposal,
                      retained_calls=retained,before_contigs=len(original.unitigs),after_contigs=len(graph.unitigs))
