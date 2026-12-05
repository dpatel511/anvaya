"""One research-only pass of mutually unique, raw-supported unitig joins.

Offsets are 0-based. Raw observations are immutable; only derived topology is
reconciled. Indexed candidate uniqueness is not proof of repeat-origin uniqueness.
"""
from collections import Counter, defaultdict
from dataclasses import replace

from anvaya.damage_string_graph import _damage_compatible_edge
from anvaya.exact_string_graph import ExactEdge, UnitigEvidencePool, _mirror, _unitigs
from anvaya.overlap_assembly import _Alignment, _CandidateDiagnostics, _candidate_alignments, _target_anchors
from anvaya.overlap_progressive import SequenceRecord, SequenceState
from anvaya.phase_graph import graph_component_coordinates
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


SETTINGS = dict(minimum_overlap=30, minimum_identity=.9, minimum_ry_identity=.99,
                anchor_k=15, anchors_per_end=8, occurrence_cap=100,
                minimum_molecules=3, minimum_distinct_sequences=3,
                minimum_quality=20, minimum_posterior=.99, passes=1)


def _raw_candidates(pool, source, target, reverse, offset):
    """Use uniquely placed votes, not every possible ancestry placement."""
    candidates = []
    for unitig, flip, shift in ((source, False, 0), (target, reverse, offset)):
        length = len(pool.derived[unitig].current.sequence)
        for p in pool.derived[unitig].raw_placements:
            read = pool.records[p.read_index].raw
            raw_reverse = p.reverse != flip
            position = shift + (length - p.offset - len(read.sequence) if flip else p.offset)
            candidates.append(_Alignment(p.read_index,
                reverse_complement(read.sequence) if raw_reverse else read.sequence,
                position, 0, raw_reverse))
    return candidates


def _project(pool, merged):
    """Compose every ancestry placement; each raw molecule votes at most once."""
    proposals = defaultdict(set)
    ancestry = [set() for _ in merged]
    for i, unitig in enumerate(merged):
        for node, reverse, offset in unitig.layout:
            length = len(pool.derived[node].current.sequence)
            for p in pool.provenance_placements[node]:
                raw_length = len(pool.records[p.read_index].raw.sequence)
                local = length - p.offset - raw_length if reverse else p.offset
                placed = replace(p, offset=offset + local, reverse=p.reverse != reverse)
                ancestry[i].add(placed)
                proposals[p.read_index].add((i, placed))
    votes = defaultdict(list)
    for placements in proposals.values():
        if len(placements) == 1:
            i, placed = next(iter(placements))
            votes[i].append(placed)
    records = []
    for i, unitig in enumerate(merged):
        read = Read(f'joined_unitig_{i+1}', unitig.sequence)
        placements = tuple(sorted(votes[i], key=lambda p: (p.read_index, p.offset, p.reverse)))
        records.append(SequenceRecord(index=i, molecule_id=-(i+1), raw=read, current=read,
            state=SequenceState.EXTENDED_CONTIG, generation=2, raw_placements=placements,
            contributing_molecules=frozenset(pool.records[p.read_index].molecule_id for p in placements)))
    result = UnitigEvidencePool(pool.records, tuple(records), tuple(tuple(sorted(ps,
        key=lambda p: (p.read_index, p.offset, p.reverse))) for ps in ancestry))
    missing = sorted(set(range(len(pool.records))) - set(proposals))
    return result, dict(placed_raw_reads=sum(len(ps)==1 for ps in proposals.values()),
        ambiguous_raw_reads=sum(len(ps)>1 for ps in proposals.values()), missing_raw_reads=len(missing))


def _discover(pool, profile):
    """Retain all provisional competitors separately from raw-supported edges."""
    sequences = tuple(r.current.sequence for r in pool.derived)
    if len(pool.provenance_placements) != len(sequences):
        raise ValueError('complete unitig ancestry is required')
    reads = [r.raw for r in pool.records]
    molecules = [r.molecule_id for r in pool.records]
    identities = [min(r.sequence, reverse_complement(r.sequence)) for r in reads]
    window = max((len(r.sequence) for r in reads), default=30)
    bits = max(1, max(map(len, sequences), default=1).bit_length())
    anchors = defaultdict(list)
    for i, sequence in enumerate(sequences):
        for anchor, p, reverse in _target_anchors(sequence, 15, 8, window):
            if len(anchors[anchor]) <= 100:
                anchors[anchor].append((i << (bits+1)) | (p << 1) | reverse)
    contigs = [r.current for r in pool.derived]
    topology_ids = list(range(len(contigs)))
    counts, blocked = Counter(), set()
    possible, supported = {}, {}
    for source, sequence in enumerate(sequences):
        trace, search = {}, _CandidateDiagnostics()
        _candidate_alignments(sequence, contigs, topology_ids, anchors, {source},
            anchor_k=15, anchors_per_read=8, maximum_anchor_occurrences=100,
            minimum_anchor_matches=1, minimum_overlap=30, minimum_identity=.9,
            minimum_ry_identity=.99, position_bits=bits, target_window=window,
            diagnostics=search, stage_trace=trace)
        if search.occurrence_capped_anchors:
            blocked.add(source)
            counts['capped_unitigs'] += 1
        for (target, reverse, offset), stage in trace.items():
            if stage not in ('selected', 'molecule_selection_rejected'):
                continue
            target_sequence = reverse_complement(sequences[target]) if reverse else sequences[target]
            left, right = max(0, -offset), max(0, offset + len(target_sequence)-len(sequence))
            if offset > 0 and right and not left:
                edge = ExactEdge((source, False), (target, reverse), offset, len(sequence)-offset)
            elif offset < 0 and left and not right:
                edge = ExactEdge((target, reverse), (source, False), -offset, len(target_sequence)+offset)
            else:
                counts['non_dovetails'] += 1
                continue
            if edge.overlap >= min(len(sequence), len(target_sequence)):
                counts['containments'] += 1
                continue
            mirror = _mirror(edge, sequences)
            key = min((edge.source, edge.target, edge.shift),
                      (mirror.source, mirror.target, mirror.shift))
            possible[key] = edge
            if key in supported:
                continue
            raw = _raw_candidates(pool, source, target, reverse, offset)
            corrections, reason = _damage_compatible_edge(reads, molecules, sequence,
                target_sequence, offset, profile, raw, profile_posterior_gate=True)
            counts[reason] += 1
            if reason not in ('exact', 'damage_compatible'):
                continue
            distinct = True
            for p, _ in corrections:
                covered = {a.read_index for a in raw if a.offset <= p < a.offset+len(a.sequence)
                    and reads[a.read_index].qualities is not None
                    and reads[a.read_index].qualities[(len(a.sequence)-1-(p-a.offset)
                        if a.reverse else p-a.offset)] >= 20}
                if len({identities[i] for i in covered}) < 3:
                    distinct = False
                    break
            if not distinct:
                counts['duplicate_sequence_support'] += 1
                continue
            positions = corrections if offset > 0 else tuple((p-offset, b) for p, b in corrections)
            supported[key] = replace(edge, corrections=positions)
    return possible, supported, blocked, counts


def _assemble(pool, possible, supported, blocked, counts):
    """Select unique ends, verify whole paths and project immutable ancestry."""
    sequences = tuple(r.current.sequence for r in pool.derived)
    outgoing, incoming = defaultdict(set), defaultdict(set)
    for key, edge in possible.items():
        for e in (edge, _mirror(edge, sequences)):
            outgoing[e.source].add(key)
            incoming[e.target].add(key)
    selected = {}
    for key, edge in supported.items():
        if edge.source[0] in blocked or edge.target[0] in blocked:
            continue
        if len(outgoing[edge.source]) != 1 or len(incoming[edge.target]) != 1:
            counts['competing_ends'] += 1
            continue
        selected[edge.source, edge.target] = edge
        mirror = _mirror(edge, sequences)
        selected[mirror.source, mirror.target] = mirror
    corrected = list(sequences)
    accepted = {}
    links_by_source = defaultdict(list)
    for edge in selected.values():
        links_by_source[edge.source[0]].append(edge)
    for component in graph_component_coordinates(sequences, selected):
        nodes = set(component.physical_nodes)
        links = [e for node in nodes for e in links_by_source[node]]
        if not links:
            continue
        if not component.consistent or len(links)//2 >= len(nodes):
            counts['inconsistent_or_cyclic_components'] += 1
            continue
        changes = defaultdict(dict)
        conflict = False
        for e in links:
            for p, base in e.corrections:
                for node, position in ((e.source, p), (e.target, p-e.shift)):
                    canonical = len(sequences[node[0]])-1-position if node[1] else position
                    value = reverse_complement(base) if node[1] else base
                    old = changes[node[0]].setdefault(canonical, value)
                    conflict |= old != value
        proposed = dict()
        for node in nodes:
            bases = list(sequences[node])
            for p, base in changes[node].items():
                bases[p] = base
            proposed[node] = ''.join(bases)
        for e in links:
            first, second = proposed[e.source[0]], proposed[e.target[0]]
            if e.source[1]:
                first = reverse_complement(first)
            if e.target[1]:
                second = reverse_complement(second)
            conflict |= first[-e.overlap:] != second[:e.overlap]
        if conflict:
            counts['path_allele_conflicts'] += 1
            continue
        for node, sequence in proposed.items():
            corrected[node] = sequence
        for e in links:
            accepted[e.source, e.target] = replace(e, corrections=())
    if not accepted:
        return pool, dict(settings=SETTINGS, counts=dict(counts), joins=0,
                          before_contigs=len(sequences), after_contigs=len(sequences))
    merged = _unitigs(tuple(corrected), accepted)
    result, placements = _project(pool, merged)
    return result, dict(settings=SETTINGS, counts=dict(counts), joins=len(accepted)//2,
        before_contigs=len(sequences), after_contigs=len(merged), placements=placements)


def join(pool, profile):
    """Retain all unjoined output and raw evidence; no iteration or read filtering."""
    return _assemble(pool, *_discover(pool, profile))
