"""Ordinary-error provisional overlaps on immutable raw reads, clean scope only.

Offsets are 0-based, half-open. A low-Q pair proposes geometry; independent
original raw witnesses certify a layout call. No pre-correction or iteration.
"""
from collections import Counter, defaultdict
from dataclasses import replace
from math import exp, log

from anvaya.exact_string_graph import (ExactEdge, _mirror, _transitive_reduction,
    _unitigs, assemble_exact_unitigs)
from anvaya.phase_graph import graph_component_coordinates
from anvaya.raw_consensus import BASES, DamageProfile, observation_likelihoods
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

SETTINGS = dict(minimum_overlap=30, seed_k=15, occurrence_cap=100,
    maximum_mismatches=1, low_quality_maximum=15, donor_quality_minimum=30,
    pair_posterior=.99, minimum_molecules=3, minimum_distinct_strings=3,
    call_posterior=.999, opposing_quality=20, passes=1)
ZERO_PROFILE = DamageProfile((),())


def anchors(sequence):
    """All canonical 15-mer positions, including repeated occurrences."""
    forward = reverse = valid = 0
    mask = (1 << 30)-1
    for p,base in enumerate(sequence):
        code = BASES.find(base)
        if code < 0:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) & mask) | code
        reverse = ((3-code) << 28) | (reverse >> 2)
        valid += 1
        if valid >= 15:
            yield min(forward,reverse),p-14,reverse < forward


def make_index(reads):
    bits = max(1,max((len(r.sequence) for r in reads),default=0).bit_length())
    index = defaultdict(list)
    for i,read in enumerate(reads):
        for anchor,p,reverse in anchors(read.sequence):
            if len(index[anchor]) <= 100:
                index[anchor].append((i << (bits+1)) | (p << 1) | reverse)
    return index,bits


def compatibility(source,target,reverse,offset):
    """Return the provisional mismatch position/base, () for exact, None to veto."""
    sequence = reverse_complement(target.sequence) if reverse else target.sequence
    quality = tuple(reversed(target.qualities)) if reverse else target.qualities
    start,stop = max(0,offset),min(len(source.sequence),offset+len(sequence))
    if stop-start < 30:
        return None
    differences = []
    for p in range(start,stop):
        a,b = source.sequence[p],sequence[p-offset]
        if a not in BASES or b not in BASES:
            return None
        if a != b:
            differences.append((p,a,b,source.qualities[p],quality[p-offset]))
            if len(differences) > 1:
                return None
    if not differences:
        return ()
    p,a,b,qa,qb = differences[0]
    if qa <= 15 and qb >= 30:
        winner = b
    elif qb <= 15 and qa >= 30:
        winner = a
    else:
        return None
    left = observation_likelihoods(a,qa,p,len(source.sequence),False,ZERO_PROFILE)
    right = observation_likelihoods(b,qb,p-offset,len(sequence),False,ZERO_PROFILE)
    weights = [x*y for x,y in zip(left,right,strict=True)]
    if weights[BASES.index(winner)]/sum(weights) < .99:
        return None
    return ((p,winner),)


def placements(source,reads,index,bits):
    offsets,capped = set(),False
    mask = (1 << bits)-1
    for anchor,p,reverse in anchors(source.sequence):
        occurrences = index.get(anchor,())
        if len(occurrences) > 100:
            capped = True
            continue
        for packed in occurrences:
            i = packed >> (bits+1)
            q = (packed >> 1) & mask
            flip = reverse != bool(packed & 1)
            if flip:
                q = len(reads[i].sequence)-q-15
            offsets.add((i,flip,p-q))
    passing = {}
    for i,reverse,offset in sorted(offsets):
        mismatch = compatibility(source,reads[i],reverse,offset)
        if mismatch is not None:
            passing[i,reverse,offset] = mismatch
    return passing,capped


def _call(reads,molecules,passing,position,base):
    poses = defaultdict(set)
    for i,reverse,offset in passing:
        poses[i].add((reverse,offset))
    observations = defaultdict(dict)
    for i,values in poses.items():
        if len(values) != 1:
            continue
        reverse,offset = next(iter(values))
        read = reads[i]
        p = position-offset
        if not 0 <= p < len(read.sequence):
            continue
        p = len(read.sequence)-1-p if reverse else p
        raw_base,quality = read.sequence[p],read.qualities[p]
        if raw_base not in BASES:
            continue
        key = (raw_base,p,len(read.sequence),reverse)
        old = observations[molecules[i]].get(key)
        if old is None or (quality,-i) > (old[2],-old[0]):
            observations[molecules[i]][key] = (i,p,quality,reverse)
    usable = [next(iter(values.values())) for values in observations.values() if len(values) == 1]
    supporters = []
    for i,p,q,reverse in usable:
        observed = reverse_complement(reads[i].sequence[p]) if reverse else reads[i].sequence[p]
        if q >= 20 and observed != base:
            return False,'opposing_high_quality'
        if q >= 30 and observed == base:
            supporters.append(i)
    identities = {min(reads[i].sequence,reverse_complement(reads[i].sequence)) for i in supporters}
    if len(supporters) < 3 or len(identities) < 3:
        return False,'insufficient_independent_support'
    scores = [0.0]*4
    for i,p,q,reverse in usable:
        read = reads[i]
        for j,value in enumerate(observation_likelihoods(read.sequence[p],q,p,len(read.sequence),reverse,ZERO_PROFILE)):
            scores[j] += log(max(value,1e-300))
    maximum = max(scores)
    posterior = exp(scores[BASES.index(base)]-maximum)/sum(exp(v-maximum) for v in scores)
    return posterior >= .999,'supported' if posterior >= .999 else 'uncertain_call'


def _valid(unitig,sequences,qualities,calls):
    for node,reverse,offset in unitig.layout:
        sequence = reverse_complement(sequences[node]) if reverse else sequences[node]
        quality = tuple(reversed(qualities[node])) if reverse else qualities[node]
        for p,(base,q) in enumerate(zip(sequence,quality,strict=True)):
            canonical = len(sequence)-1-p if reverse else p
            called = calls.get((node,canonical))
            if called is not None and reverse:
                called = reverse_complement(called)
            if base != unitig.sequence[offset+p] and (q > 15 or called != unitig.sequence[offset+p]):
                return False
    return True


def _spelling_calls(sequences,qualities,edges,ordinary):
    """Render only certified calls; incompatible contexts keep original edges."""
    rendered = list(sequences)
    calls,bad = {},set()
    added_by_source = defaultdict(list)
    for key in ordinary:
        added_by_source[edges[key].source[0]].append(edges[key])
    for component in graph_component_coordinates(sequences,edges):
        nodes = set(component.physical_nodes)
        added = [e for node in nodes for e in added_by_source[node]]
        if not added:
            continue
        if not component.consistent:
            bad.update(nodes)
            continue
        placed = {p.node_index:p for p in component.placements}
        positions,conflict = {},False
        for e in added:
            node = placed[e.source[0]]
            flip = node.reverse != e.source[1]
            for p,base in e.corrections:
                position = node.offset+(len(sequences[e.source[0]])-1-p if flip else p)
                latent = reverse_complement(base) if flip else base
                if position in positions and positions[position] != latent:
                    conflict = True
                positions[position] = latent
        local = {}
        for node in component.placements:
            bases = list(sequences[node.node_index])
            for position,base in positions.items():
                p = position-node.offset
                if not 0 <= p < len(bases):
                    continue
                p = len(bases)-1-p if node.reverse else p
                latent = reverse_complement(base) if node.reverse else base
                if bases[p] != latent:
                    if qualities[node.node_index][p] > 15:
                        conflict = True
                    local[node.node_index,p] = latent
                    bases[p] = latent
            local[node.node_index] = ''.join(bases)
        if conflict:
            bad.update(nodes)
            continue
        for key,value in local.items():
            if isinstance(key,tuple):
                calls[key] = value
            else:
                rendered[key] = value
    return tuple(rendered),calls,bad


def assemble(reads,molecule_ids=None):
    """Add quality-confirmed ordinary-error edges to the unchanged exact core."""
    if any(r.qualities is None or len(r.qualities) != len(r.sequence) for r in reads):
        raise ValueError('original complete qualities required')
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError('molecule IDs must match original reads')
    exact = assemble_exact_unitigs(reads)
    sequences = exact.topology_sequences
    qualities = [[0]*len(s) for s in sequences]
    direct = {}
    for p in exact.evidence_placements:
        read = reads[p.raw_index]
        if p.offset == 0 and len(read.sequence) == len(sequences[p.topology_node]):
            direct[p.raw_index] = (p.topology_node,p.reverse)
            qs = tuple(reversed(read.qualities)) if p.reverse else read.qualities
            qualities[p.topology_node] = [max(a,b) for a,b in zip(qualities[p.topology_node],qs,strict=True)]
    index,bits = make_index(reads)
    proposed,blocked,counts,capped_nodes = defaultdict(dict),set(),Counter(),set()
    original = {(e.source,e.target):e for e in exact.candidate_edges}
    for source,sequence in enumerate(sequences):
        passing,capped = placements(Read(str(source),sequence,tuple(qualities[source])),reads,index,bits)
        if capped:
            counts['capped_queries'] += 1
            capped_nodes.add(source)
            continue
        for (raw_index,reverse,offset),mismatch in passing.items():
            if not mismatch or raw_index not in direct:
                continue
            target,raw_flip = direct[raw_index]
            if target == source:
                continue
            target_flip = raw_flip != reverse
            view = Read(str(target),sequences[target],tuple(qualities[target]))
            mismatch = compatibility(Read(str(source),sequence,tuple(qualities[source])),view,target_flip,offset)
            if not mismatch:
                continue
            if offset > 0 and offset+len(view.sequence) > len(sequence):
                edge = ExactEdge((source,False),(target,target_flip),offset,len(sequence)-offset,mismatch)
            elif offset < 0 and offset+len(view.sequence) < len(sequence):
                changes = tuple((p-offset,b) for p,b in mismatch)
                edge = ExactEdge((target,target_flip),(source,False),-offset,len(view.sequence)+offset,changes)
            else:
                counts['non_dovetail'] += 1
                continue
            mirror = _mirror(edge,sequences)
            key = min((edge.source,edge.target),(mirror.source,mirror.target))
            proposed[key][min((edge.source,edge.target,edge.shift),(mirror.source,mirror.target,mirror.shift))] = edge
            counts['provisional_ordinary_edges'] += 1
            outcomes = [_call(reads,molecules,passing,p,b) for p,b in mismatch]
            confirmed = all(ok for ok,_ in outcomes)
            if not confirmed:
                for e in (edge,mirror):
                    blocked.add((e.source,'out'))
                    blocked.add((e.target,'in'))
                for _,reason in outcomes:
                    counts[reason] += 1
    edges = dict(original)
    ordinary = set()
    for alternatives in proposed.values():
        if len(alternatives) != 1:
            counts['alternative_offsets'] += 1
            continue
        edge = next(iter(alternatives.values()))
        mirror = _mirror(edge,sequences)
        pair = (edge.source,edge.target)
        if pair in original or edge.source[0] in capped_nodes or edge.target[0] in capped_nodes or (edge.source,'out') in blocked or (edge.target,'in') in blocked:
            counts['blocked_or_existing_pair'] += 1
            continue
        for e in (edge,mirror):
            edges[e.source,e.target] = e
            ordinary.add((e.source,e.target))
    # Calls are rendered only after provisional geometry and joint evidence are
    # frozen. Rendered bases never feed candidate discovery or raw voting.
    rendered,calls,bad = _spelling_calls(sequences,qualities,edges,ordinary)
    edges = {key:e for key,e in edges.items() if key not in ordinary or not {e.source[0],e.target[0]} & bad}
    geometry = {key:replace(e,corrections=()) for key,e in edges.items()}
    reduced = _transitive_reduction(geometry,rendered)
    unitigs = _unitigs(rendered,reduced)
    assert all(_valid(u,sequences,qualities,calls) for u in unitigs)
    counts['context_fallback_nodes'] = len(bad)
    counts['certified_rendered_bases'] = len(calls)
    counts['ordinary_physical_edges'] = len(set(edges) & ordinary)//2
    graph = replace(exact,candidate_edges=tuple(sorted(edges.values(),key=lambda e:(e.source,e.target))),
                    reduced_edges=tuple(sorted((edges[key] for key in reduced),key=lambda e:(e.source,e.target))),unitigs=unitigs)
    return graph,dict(settings=SETTINGS,counts=dict(counts),before_contigs=len(exact.unitigs),after_contigs=len(unitigs),
                      layout_calls=[dict(node=node,position_0based=p,after=base) for (node,p),base in sorted(calls.items())])
