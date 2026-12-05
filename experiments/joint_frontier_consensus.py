"""Research-only joint raw consensus of coordinate-consistent fork contexts.

One pass after supported joins. All offsets are 0-based, half-open. Each parent
has one owner; no copied prefix outputs, raw correction, reference or iteration.
"""
from collections import Counter, defaultdict
from math import exp, log

from anvaya.damage_string_graph import _damage_compatible_edge
from anvaya.exact_string_graph import ExactUnitig, _mirror
from anvaya.overlap_assembly import _Alignment
from anvaya.phase_graph import graph_component_coordinates
from anvaya.raw_consensus import observation_likelihoods
from anvaya.sequences import reverse_complement
from supported_unitig_joins import SETTINGS as JOIN_SETTINGS, _discover, _project

SETTINGS = dict(JOIN_SETTINGS, maximum_context_nodes=64, maximum_context_bases=10000,
                minimum_frontier_bases=1)


def _raw_layout(pool, layout):
    proposals = defaultdict(set)
    for node, reverse, offset in layout:
        length = len(pool.derived[node].current.sequence)
        for p in pool.derived[node].raw_placements:
            raw = pool.records[p.read_index].raw
            if (p.read_start, p.read_stop) != (0, len(raw.sequence)):
                return None
            local = length-p.offset-len(raw.sequence) if reverse else p.offset
            proposals[p.read_index].add((offset+local, p.reverse != reverse))
    return {i: next(iter(ps)) for i, ps in proposals.items() if len(ps) == 1}


def _columns(pool, raw_layout):
    """One unambiguous original observation per molecule, using physical ends."""
    columns = defaultdict(lambda: defaultdict(dict))
    for i, (offset, reverse) in raw_layout.items():
        record = pool.records[i]
        read = record.raw
        if read.qualities is None:
            continue
        for p, (base, quality) in enumerate(zip(read.sequence, read.qualities, strict=True)):
            if quality < 20:
                continue
            position = offset+(len(read.sequence)-1-p if reverse else p)
            observation = (base, p, len(read.sequence), reverse)
            values = columns[position][record.molecule_id]
            previous = values.get(observation)
            if previous is None or (quality, -i) > (previous[3], -previous[0]):
                values[observation] = (i, p, reverse, quality)
    return {p: [next(iter(values.values())) for values in molecules.values() if len(values) == 1]
            for p, molecules in columns.items()}


def _enough(pool, observations):
    identities = {min(pool.records[i].raw.sequence, reverse_complement(pool.records[i].raw.sequence))
                  for i, _, _, _ in observations}
    return len(observations) >= 3 and len(identities) >= 3


def _posterior(pool, observations, base, profile):
    scores = [0.0]*4
    for i, p, reverse, quality in observations:
        read = pool.records[i].raw
        for j, likelihood in enumerate(observation_likelihoods(read.sequence[p], quality, p,
                                                               len(read.sequence), reverse, profile)):
            scores[j] += log(max(likelihood, 1e-300))
    maximum = max(scores)
    return exp(scores['ACGT'.index(base)]-maximum)/sum(exp(v-maximum) for v in scores)


def _context(pool, sequences, component, edges, profile):
    layout = tuple((p.node_index, p.reverse, p.offset) for p in component.placements)
    raw_layout = _raw_layout(pool, layout)
    if raw_layout is None:
        return None, 'partial_raw_votes', {}
    columns = _columns(pool, raw_layout)
    alleles = [set() for _ in range(component.span)]
    for node, reverse, offset in layout:
        sequence = reverse_complement(sequences[node]) if reverse else sequences[node]
        for p, base in enumerate(sequence, offset):
            alleles[p].add(base)
    if any(not bases for bases in alleles):
        return None, 'uncovered_context', {}
    raw_reads = {i: pool.records[i].raw for i in raw_layout}
    molecules = {i: pool.records[i].molecule_id for i in raw_layout}
    oriented_raw = {i: reverse_complement(raw_reads[i].sequence) if reverse else raw_reads[i].sequence
                    for i, (_, reverse) in raw_layout.items()}
    spelling, corrections = [], []
    for p, bases in enumerate(alleles):
        if len(bases) == 1:
            spelling.append(next(iter(bases)))
            continue
        if len(bases) != 2 or not _enough(pool, columns.get(p, ())):
            return None, 'insufficient_or_multiallelic_context', {}
        first, second = sorted(bases)
        candidates = [_Alignment(i, oriented_raw[i], offset-p, 0, reverse)
                      for i, (offset, reverse) in raw_layout.items()]
        changes, reason = _damage_compatible_edge(raw_reads, molecules, first, second, 0,
            profile, candidates, profile_posterior_gate=True)
        if reason != 'damage_compatible':
            return None, 'context_'+reason, {}
        base = changes[0][1]
        spelling.append(base)
        corrections.append((p, base))
    sequence = ''.join(spelling)
    outgoing = defaultdict(list)
    for edge in edges:
        outgoing[edge.source].append(edge)
    placement = {p.node_index: p for p in component.placements}
    frontiers, supported_bases = 0, 0
    for source, alternatives in sorted(outgoing.items()):
        if len(alternatives) < 2:
            continue
        # Whole-context consistency has established identical corrected bases
        # wherever alternatives overlap. Test their common extending interval.
        frontiers += 1
        node = placement[source[0]]
        forward = node.reverse == source[1]
        length = min(len(sequences[e.target[0]])-e.overlap for e in alternatives)
        n = 0
        for distance in range(length):
            p = node.offset+len(sequences[source[0]])+distance if forward else node.offset-1-distance
            if not 0 <= p < len(sequence):
                return None, 'frontier_geometry', {}
            observations = columns.get(p, ())
            if not _enough(pool, observations) or _posterior(pool, observations, sequence[p], profile) < .99:
                break
            n += 1
        if n < SETTINGS['minimum_frontier_bases']:
            return None, 'unsupported_frontier', {}
        supported_bases += n
    if not frontiers:
        return None, 'no_fork', {}
    mirror = reverse_complement(sequence)
    if mirror < sequence:
        sequence = mirror
        layout = tuple((i, not reverse, component.span-offset-len(sequences[i]))
                       for i, reverse, offset in layout)
    return ExactUnitig(sequence, tuple(sorted(layout, key=lambda p: (p[2], p[0], p[1])))), 'accepted', dict(
        parents=len(layout), span=component.span, corrected_columns=len(corrections),
        tested_frontiers=frontiers, supported_frontier_bases=supported_bases)


def extend(pool, profile):
    """Coalesce closed candidate contexts once; retain every rejected parent."""
    sequences = tuple(record.current.sequence for record in pool.derived)
    possible, _, blocked, discovery = _discover(pool, profile)
    edges = {}
    for edge in possible.values():
        for e in (edge, _mirror(edge, sequences)):
            edges[e.source, e.target, e.shift] = e
    counts, accepted, outputs = Counter(), [], []
    by_node = defaultdict(list)
    for edge in edges.values():
        by_node[edge.source[0]].append(edge)
    for component in graph_component_coordinates(sequences, edges):
        nodes = set(component.physical_nodes)
        links = [e for i in component.physical_nodes for e in by_node[i]]
        if len(nodes) < 3:
            reason, merged, details = 'too_few_context_nodes', None, {}
        elif nodes & blocked:
            reason, merged, details = 'capped_context', None, {}
        elif not component.consistent:
            reason, merged, details = 'inconsistent_context', None, {}
        elif len(nodes) > SETTINGS['maximum_context_nodes'] or component.span > SETTINGS['maximum_context_bases']:
            reason, merged, details = 'context_limit', None, {}
        else:
            merged, reason, details = _context(pool, sequences, component, links, profile)
        counts[reason] += 1
        if merged is None:
            outputs.extend(ExactUnitig(sequences[i], ((i, False, 0),)) for i in sorted(nodes))
        else:
            outputs.append(merged)
            accepted.append(details)
    audit = dict(settings=SETTINGS, discovery=dict(discovery), counts=dict(counts), contexts=accepted,
        before_contigs=len(sequences), after_contigs=len(outputs), coalesced_contexts=len(accepted),
        before_bases=sum(map(len, sequences)), after_bases=sum(len(u.sequence) for u in outputs))
    if not accepted:
        return pool, audit
    owners = [i for u in outputs for i, _, _ in u.layout]
    assert len(owners) == len(set(owners)) and set(owners) == set(range(len(sequences)))
    assert audit['after_bases'] <= audit['before_bases']
    outputs.sort(key=lambda u: (u.sequence, u.layout))
    result, placements = _project(pool, outputs)
    assert placements['missing_raw_reads'] == 0
    audit['placements'] = placements
    return result, audit
