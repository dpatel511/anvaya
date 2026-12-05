"""Research-only linked-allele veto for candidate exact graph edges.

Offsets and phase markers are 0-based. This never adds a graph edge or
assigns an unlinked/shared node to a strain; raw molecules remain immutable.
"""

from collections import defaultdict
from dataclasses import replace

from anvaya.exact_string_graph import (
    _canonical_groups, _transitive_reduction, _unitigs,
    assemble_damage_aware_unitigs, assemble_exact_unitigs,
)
from anvaya.phase_graph import phase_graph_components
from anvaya.raw_consensus import DamageProfile


def linked_molecule_classes(reads, profile, molecule_ids=None):
    """Return molecule labels only from complete two-molecule phase links."""
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")
    source, _ = assemble_damage_aware_unitigs(reads, profile, molecules)
    sequences, raw_groups = _canonical_groups(reads)
    groups = dict(zip(sequences, raw_groups))
    edges = {(edge.source, edge.target): edge for edge in source.reduced_edges}
    components = phase_graph_components(
        reads, molecules, source.topology_sequences, groups, edges, profile,
    )
    labels = defaultdict(dict)
    conflicts = set()
    links = 0
    for component_index, component in enumerate(components):
        if component.phase is None:
            continue
        phase = component.phase.phase
        parent = {}

        def root(node):
            parent.setdefault(node, node)
            while parent[node] != node:
                parent[node] = parent[parent[node]]
                node = parent[node]
            return node

        for link in phase.links:
            links += 1
            for left, right, _ in link.allele_pair_molecules:
                a = root((link.left_position_0based, left))
                b = root((link.right_position_0based, right))
                parent[b] = a
        block_by_position = {
            position: block_index
            for block_index, block in enumerate(phase.blocks)
            for position in block if len(block) > 1
        }
        for position, allele, supporting in phase.marker_alleles:
            token = (position, allele)
            if token not in parent:
                continue
            block = (component_index, block_by_position[position])
            for molecule in supporting:
                key = molecule, block
                label = root(token)
                previous = labels[molecule].get(block)
                if previous is not None and previous != label:
                    conflicts.add(key)
                labels[molecule][block] = label
    for molecule, block in conflicts:
        labels[molecule].pop(block, None)
    return dict(labels), {"phase_links": links, "conflicting_molecule_blocks": len(conflicts)}


def node_phase_labels(graph, molecule_labels, molecule_ids=None):
    """Project a block label only when every raw node occupant agrees."""
    raw_count = max((placement.raw_index for placement in graph.evidence_placements),
                    default=-1) + 1
    molecules = list(range(raw_count)) if molecule_ids is None else molecule_ids
    if len(molecules) < raw_count:
        raise ValueError("molecule IDs do not cover graph raw evidence")
    by_node = defaultdict(set)
    for placement in graph.evidence_placements:
        by_node[placement.topology_node].add(molecules[placement.raw_index])
    node_labels = {}
    for node, occupants in by_node.items():
        shared_blocks = set.intersection(*(set(molecule_labels.get(m, ()))
                                           for m in occupants))
        node_labels[node] = {
            block: next(iter({molecule_labels[m][block] for m in occupants}))
            for block in shared_blocks
            if len({molecule_labels[m][block] for m in occupants}) == 1
        }
    return node_labels


def veto_incompatible_edges(graph, molecule_labels, molecule_ids=None):
    """Remove edges whose endpoint raw groups have opposite linked labels."""
    node_labels = node_phase_labels(graph, molecule_labels, molecule_ids)
    removed = set()
    for edge in graph.candidate_edges:
        left = node_labels.get(edge.source[0], {})
        right = node_labels.get(edge.target[0], {})
        if any(left[block] != right[block] for block in left.keys() & right.keys()):
            removed.add((edge.source, edge.target))
            removed.add(((edge.target[0], not edge.target[1]),
                         (edge.source[0], not edge.source[1])))
    retained = {
        (edge.source, edge.target): edge for edge in graph.candidate_edges
        if (edge.source, edge.target) not in removed
    }
    reduced = _transitive_reduction(retained, graph.topology_sequences)
    return replace(
        graph,
        candidate_edges=tuple(sorted(retained.values(),
                                     key=lambda edge: (edge.source, edge.target))),
        reduced_edges=tuple(sorted(reduced.values(),
                                   key=lambda edge: (edge.source, edge.target))),
        unitigs=_unitigs(graph.topology_sequences, reduced),
    ), len(removed) // 2


def guarded_candidate(reads, normalized, profile, molecule_ids=None):
    labels, diagnostics = linked_molecule_classes(reads, profile, molecule_ids)
    candidate = assemble_exact_unitigs(normalized)
    guarded, removed = veto_incompatible_edges(candidate, labels, molecule_ids)
    return guarded, {**diagnostics, "labeled_molecules": len(labels),
                     "vetoed_physical_edges": removed}
