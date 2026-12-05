"""Research-only path-state threading through shared exact-graph nodes.

All node offsets are 0-based. This emits evidence paths, never production FASTA.
One complete linked allele block supplies a state; an unlinked branch cannot.
"""

from collections import defaultdict
from dataclasses import dataclass

from anvaya.exact_string_graph import _spell
from anvaya.phase_graph import graph_component_coordinates


@dataclass(frozen=True, slots=True)
class ThreadedPath:
    block: tuple[int, int]
    label: tuple[int, int]
    sequence: str
    layout: tuple[tuple[int, bool, int], ...]


def thread_paths(graph, node_labels):
    """Find unique state-compatible walks between two labelled graph nodes.

    State may pass through unlabelled nodes. Nodes labelled with a different
    allele for the same phase block are excluded. More than one possible walk,
    inconsistent coordinates or missing linkage causes abstention.
    """
    by_state = defaultdict(set)
    for node, labels in node_labels.items():
        for block, label in labels.items():
            by_state[block, label].add(node)
    paths = []
    diagnostics = defaultdict(int)
    for (block, label), labeled in sorted(by_state.items()):
        if len(labeled) < 2:
            diagnostics["insufficient_labeled_nodes"] += 1
            continue
        permitted = {
            node for node in range(len(graph.topology_sequences))
            if block not in node_labels.get(node, {})
            or node_labels[node][block] == label
        }
        edges = {
            (edge.source, edge.target): edge for edge in graph.reduced_edges
            if edge.source[0] in permitted and edge.target[0] in permitted
            and not edge.corrections
        }
        outgoing = defaultdict(list)
        for edge in edges.values():
            outgoing[edge.source].append(edge.target)
        for component in graph_component_coordinates(graph.topology_sequences, edges):
            present = labeled & set(component.physical_nodes)
            if len(present) < 2:
                continue
            if not component.consistent:
                diagnostics["coordinate_conflicts"] += 1
                continue
            ordered = sorted(
                (item for item in component.placements if item.node_index in present),
                key=lambda item: (item.offset, item.node_index),
            )
            first_offset, last_offset = ordered[0].offset, ordered[-1].offset
            starts = [item for item in ordered if item.offset == first_offset]
            ends = [item for item in ordered if item.offset == last_offset]
            if len(starts) != 1 or len(ends) != 1 or first_offset == last_offset:
                diagnostics["ambiguous_endpoints"] += 1
                continue
            start = (starts[0].node_index, starts[0].reverse)
            end = (ends[0].node_index, ends[0].reverse)
            component_nodes = {(item.node_index, item.reverse)
                               for item in component.placements}
            stack = [(start, (start,))]
            found = []
            while stack and len(found) < 2:
                node, path = stack.pop()
                if node == end:
                    found.append(path)
                    continue
                for target in outgoing[node]:
                    if target in component_nodes and target not in path:
                        stack.append((target, (*path, target)))
            if len(found) != 1:
                diagnostics["ambiguous_or_unreachable_walks"] += 1
                continue
            if len({node for node, _ in found[0]} & present) < 2:
                diagnostics["insufficient_path_markers"] += 1
                continue
            unitig = _spell(found[0], edges, graph.topology_sequences)
            paths.append(ThreadedPath(block, label, unitig.sequence, unitig.layout))
    return tuple(sorted(paths, key=lambda item: (item.block, item.label, item.sequence))), dict(diagnostics)
