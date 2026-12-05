"""Research-only contraction of closed branches with identical spelled sequence.

Coordinates are 0-based, half-open. Raw records are never corrected or removed.
Unlike similarity-based bubble popping, any coordinate/base disagreement abstains.
"""
from collections import Counter, defaultdict

from anvaya.exact_string_graph import (EvidencePlacement, ExactEdge, ExactStringGraph,
    _oriented_sequence, _transitive_reduction, _unitigs)
from anvaya.sequences import reverse_complement

SETTINGS = dict(maximum_nodes=64, maximum_bases=5000, passes=1, exact_spelling=True)


def _region(source, outgoing, incoming, sequences):
    """Find the earliest closed reconvergence; outside predecessors block it."""
    offsets, processed, frontier = {source: 0}, set(), {source}
    while frontier:
        if processed and len(frontier) == 1:
            sink = next(iter(frontier))
            if not incoming[sink] <= processed:
                return None, 'outside_predecessor'
            nodes = processed | {sink}
            if len({i for i, _ in nodes}) != len(nodes):
                return None, 'reused_physical_node'
            length = offsets[sink] + len(sequences[sink[0]])
            if length > SETTINGS['maximum_bases']:
                return None, 'span_limit'
            bases = [None]*length
            for node in nodes:
                start = offsets[node]
                sequence = _oriented_sequence(sequences, node)
                if start < 0 or start+len(sequence) > length:
                    return None, 'coordinate_conflict'
                for p, base in enumerate(sequence, start):
                    if bases[p] not in (None, base):
                        return None, 'different_sequence'
                    bases[p] = base
            if None in bases:
                return None, 'uncovered_sequence'
            return (source, sink, {n: offsets[n] for n in nodes}, ''.join(bases)), 'identical'
        ready = [n for n in frontier if n == source or incoming[n] <= processed]
        if not ready:
            return None, 'outside_predecessor_or_cycle'
        node = min(ready, key=lambda n: (offsets[n], _oriented_sequence(sequences, n), n))
        frontier.remove(node)
        processed.add(node)
        if not outgoing[node]:
            return None, 'dead_end'
        for edge in outgoing[node]:
            position = offsets[node]+edge.shift
            if edge.shift <= 0 or edge.target in processed:
                return None, 'cycle'
            if edge.target in offsets and offsets[edge.target] != position:
                return None, 'coordinate_conflict'
            offsets[edge.target] = position
            if position+len(sequences[edge.target[0]]) > SETTINGS['maximum_bases']:
                return None, 'span_limit'
            frontier.add(edge.target)
        if len(offsets) > SETTINGS['maximum_nodes']:
            return None, 'node_limit'
    return None, 'no_reconvergence'


def reconcile(graph, reads):
    """One pass, preserving every raw-to-topology placement and exterior edge."""
    sequences = graph.topology_sequences
    outgoing, incoming = defaultdict(list), defaultdict(set)
    for edge in graph.reduced_edges:
        if edge.corrections:
            return graph, dict(settings=SETTINGS, contractions=0, counts={'corrected_edges': 1})
        outgoing[edge.source].append(edge)
        incoming[edge.target].add(edge.source)
    starts = sorted((n for n in outgoing if len(outgoing[n]) > 1),
                    key=lambda n: (_oriented_sequence(sequences, n), n))
    regions, occupied, counts = [], set(), Counter()
    for source in starts:
        if source[0] in occupied:
            continue
        region, reason = _region(source, outgoing, incoming, sequences)
        counts[reason] += 1
        if region is None:
            continue
        physical = {n[0] for n in region[2]}
        if physical & occupied:
            counts['overlapping_region'] += 1
            continue
        occupied.update(physical)
        regions.append(region)
    audit = dict(settings=SETTINGS, contractions=0, counts=dict(counts),
                 before_contigs=len(graph.unitigs), after_contigs=len(graph.unitigs))
    if not regions:
        return graph, audit

    # Each old physical node maps to (new node, orientation, canonical offset).
    mapping, merged = {}, []
    for i in sorted(set(range(len(sequences)))-occupied, key=lambda i: sequences[i]):
        mapping[i] = (len(merged), False, 0)
        merged.append(sequences[i])
    for _, _, offsets, spelling in regions:
        reverse = reverse_complement(spelling)
        flip = reverse < spelling
        index = len(merged)
        merged.append(reverse if flip else spelling)
        for (i, orientation), offset in offsets.items():
            position = len(spelling)-offset-len(sequences[i]) if flip else offset
            mapping[i] = (index, orientation != flip, position)
    merged = tuple(merged)
    edges = {}
    for edge in graph.reduced_edges:
        a, ar, ap = mapping[edge.source[0]]
        b, br, bp = mapping[edge.target[0]]
        if a == b:
            continue
        source = (a, ar != edge.source[1])
        target = (b, br != edge.target[1])
        source_offset = len(merged[a])-ap-len(sequences[edge.source[0]]) if source[1] else ap
        target_offset = len(merged[b])-bp-len(sequences[edge.target[0]]) if target[1] else bp
        shift = source_offset+edge.shift-target_offset
        overlap = len(merged[a])-shift
        first, second = _oriented_sequence(merged, source), _oriented_sequence(merged, target)
        if not 0 < overlap < min(len(first), len(second)) or first[-overlap:] != second[:overlap]:
            audit['counts']['exterior_geometry_conflict'] = 1
            return graph, audit
        proposed = ExactEdge(source, target, shift, overlap)
        previous = edges.get((source, target))
        if previous is not None and previous != proposed:
            audit['counts']['exterior_offset_conflict'] = 1
            return graph, audit
        edges[source, target] = proposed
    evidence = set()
    for p in graph.evidence_placements:
        node, reverse, offset = mapping[p.topology_node]
        raw_length = len(reads[p.raw_index].sequence)
        local = len(sequences[p.topology_node])-p.offset-raw_length if reverse else p.offset
        evidence.add(EvidencePlacement(p.raw_index, node, p.reverse != reverse, offset+local))
    reduced = _transitive_reduction(edges, merged)
    unitigs = _unitigs(merged, reduced)
    result = ExactStringGraph(merged, tuple(sorted(edges.values(), key=lambda e: (e.source, e.target))),
        tuple(sorted(reduced.values(), key=lambda e: (e.source, e.target))), unitigs,
        tuple(sorted(evidence, key=lambda p: (p.raw_index, p.topology_node, p.reverse, p.offset))),
        graph.contained_groups, sum(n > 1 for n in Counter(p.raw_index for p in evidence).values()))
    audit.update(contractions=len(regions), after_contigs=len(unitigs))
    return result, audit
