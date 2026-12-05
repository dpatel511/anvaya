"""One research-only ordering pass through raw-supported open unitig forks.

All offsets are 0-based. An alternative edge can stop competing only when a
supported two-edge path has the same endpoints, coordinates and corrected
spelling. Other alternatives and immutable molecule evidence remain visible.
"""
from collections import defaultdict

from anvaya.exact_string_graph import _mirror, _oriented_sequence
from supported_unitig_joins import SETTINGS as JOIN_SETTINGS, _assemble, _discover

SETTINGS = dict(JOIN_SETTINGS, maximum_two_step_checks=100, maximum_spelled_bases=10000)


def _spelling(sequences, path):
    """Patch only explicitly supported endpoint bases; verify every overlap."""
    changes = defaultdict(dict)
    nodes = [path[0].source]
    for edge in path:
        if edge.source != nodes[-1] or edge.target in nodes or edge.shift <= 0:
            return None
        nodes.append(edge.target)
        for position, base in edge.corrections:
            for node, local in ((edge.source, position), (edge.target, position-edge.shift)):
                if not 0 <= local < len(sequences[node[0]]):
                    return None
                old = changes[node].setdefault(local, base)
                if old != base:
                    return None
    corrected = {}
    for node in nodes:
        bases = list(_oriented_sequence(sequences, node))
        for p, base in changes[node].items():
            bases[p] = base
        corrected[node] = ''.join(bases)
    spelling, offset = corrected[nodes[0]], 0
    for edge in path:
        first, second = corrected[edge.source], corrected[edge.target]
        if edge.shift != len(first)-edge.overlap or first[-edge.overlap:] != second[:edge.overlap]:
            return None
        if offset+edge.shift != len(spelling)-edge.overlap:
            return None
        spelling += second[edge.overlap:]
        offset += edge.shift
    return spelling


def extend(pool, profile):
    sequences = tuple(r.current.sequence for r in pool.derived)
    possible, supported, blocked, counts = _discover(pool, profile)
    # Do not overwrite alternative offsets between the same oriented endpoints.
    offsets = defaultdict(set)
    for edge in possible.values():
        for e in (edge, _mirror(edge, sequences)):
            offsets[e.source, e.target].add(e.shift)
    edges, keys = {}, {}
    for key, edge in supported.items():
        if edge.source[0] in blocked or edge.target[0] in blocked:
            continue
        for e in (edge, _mirror(edge, sequences)):
            if len(offsets[e.source, e.target]) == 1:
                edges[e.source, e.target] = e
                keys[e.source, e.target] = key
    outgoing = defaultdict(list)
    for edge in edges.values():
        outgoing[edge.source].append(edge)
    removed = set()
    for direct in sorted(edges.values(), key=lambda e: (e.shift, e.source, e.target)):
        key = keys[direct.source, direct.target]
        if key in removed:
            continue
        if len(sequences[direct.source[0]])+len(sequences[direct.target[0]])-direct.overlap > SETTINGS['maximum_spelled_bases']:
            counts['ordering_span_limit'] += 1
            continue
        alternatives = [(first, edges[first.target, direct.target])
            for first in outgoing[direct.source]
            if first.target != direct.target and (first.target, direct.target) in edges
            and first.shift+edges[first.target, direct.target].shift == direct.shift
            and keys[first.source, first.target] not in removed
            and keys[first.target, direct.target] not in removed]
        if len(alternatives) > SETTINGS['maximum_two_step_checks']:
            counts['ordering_check_limit'] += 1
            continue
        expected = _spelling(sequences, (direct,))
        if expected is None:
            continue
        for path in alternatives:
            counts['ordering_path_checks'] += 1
            if _spelling(sequences, path) == expected:
                removed.add(key)
                break
    counts['ordered_redundant_edges'] = len(removed)
    result, audit = _assemble(pool, {k: e for k, e in possible.items() if k not in removed},
        {k: e for k, e in supported.items() if k not in removed}, blocked, counts)
    audit['settings'] = SETTINGS
    return result, audit
