"""Research-only cumulative phase constraints on exact unitig paths.

Preserve all maximal conflict-free subpaths; no arbitrary branch ownership.
Raw molecule identity is unchanged. Offsets are 0-based, half-open.
"""

from collections import defaultdict
from dataclasses import replace

from anvaya.exact_string_graph import _spell


def maximal_intervals(nodes, conflicts):
    """Maximal contiguous intervals without any incompatible node pair.

    A conflict across a conserved middle node still stops the complete path.
    Singleton nodes are retained. Input constraints are symmetric pairs.
    """
    incompatible = defaultdict(set)
    for left, right in conflicts:
        if left == right:
            raise ValueError('incompatible evidence collapsed into one topology node')
        incompatible[left].add(right)
        incompatible[right].add(left)
    last = {}
    start = 0
    intervals = []
    for end, node in enumerate(nodes):
        boundary = max((last.get(other, -1) + 1
                        for other in incompatible[node]), default=0)
        if boundary > start:
            intervals.append((start, end))
            start = boundary
        last[node] = end
    if nodes:
        intervals.append((start, len(nodes)))
    return tuple(intervals)


def extract(graph, incompatible_molecules, molecule_ids):
    """Project only unique topology placements, recording unresolved pairs.

    This does not invent links across branches or resolve repeat placements.
    An internal collapse is an explicit failed candidate, never silently dropped.
    """
    placements_by_molecule = defaultdict(set)
    for placement in graph.evidence_placements:
        placements_by_molecule[molecule_ids[placement.raw_index]].add(
            (placement.topology_node, placement.reverse, placement.offset))
    constraints = set()
    unresolved = 0
    for left, right in sorted(incompatible_molecules):
        a, b = placements_by_molecule[left], placements_by_molecule[right]
        if len(a) != 1 or len(b) != 1:
            unresolved += 1
            continue
        pair = tuple(sorted((next(iter(a))[0], next(iter(b))[0])))
        if pair[0] == pair[1]:
            raise ValueError('incompatible evidence collapsed into one topology node')
        constraints.add(pair)
    edges = {(e.source, e.target): e for e in graph.reduced_edges}
    unitigs = {}
    splits = 0
    for unitig in graph.unitigs:
        path = tuple((node, reverse) for node, reverse, _ in unitig.layout)
        intervals = maximal_intervals(tuple(node for node, _ in path), constraints)
        splits += len(intervals) - 1
        for start, stop in intervals:
            retained = _spell(path[start:stop], edges, graph.topology_sequences)
            unitigs[retained.sequence, retained.layout] = retained
    return replace(graph, unitigs=tuple(unitigs[key] for key in sorted(unitigs))), dict(
        incompatible_molecule_pairs=len(incompatible_molecules),
        topology_conflicts=len(constraints), unresolved_conflict_pairs=unresolved,
        path_splits=splits)
