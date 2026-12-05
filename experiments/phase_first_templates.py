"""Research-only phase-first normalization; no reference enters construction.

Offsets are 0-based and raw intervals half-open. Provisional neighborhoods are
not accepted assembly edges. Raw reads and their qualities remain immutable.
"""

from collections import Counter, defaultdict
from dataclasses import replace
from itertools import combinations

from anvaya.local_templates import local_template_candidate
from anvaya.overlap_assembly import _CandidateDiagnostics, _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.overlap_progressive import ProgressiveSequencePool
from anvaya.phase_blocks import phase_placements
from anvaya.raw_consensus import RawPlacement


def seed_group(pool, placements, profile, incompatible_pairs=None):
    """Partition unfiltered observations before any single-template inference.

    The first placement is the seed. Independent marker blocks, incomplete links
    and a seed without an unambiguous marker assignment all cause abstention.
    Conserved molecules cannot connect two supported allele groups.
    """
    minimum = min(p.offset for p in placements)
    shifted = tuple(replace(p, offset=p.offset - minimum) for p in placements)
    span = max(p.offset + len(pool.records[p.read_index].raw.sequence) for p in shifted)
    evidence = phase_placements(pool, span, shifted, profile)
    phase = evidence.phase
    diagnostics = Counter(markers=len(phase.variable_positions_0based),
                          links=len(phase.links))
    seed = placements[0].read_index
    if evidence.diagnostics.ambiguous_molecules:
        diagnostics['ambiguous_placements'] += 1
        return (seed,), diagnostics
    if not phase.variable_positions_0based:
        diagnostics['no_markers'] += 1
        return tuple(p.read_index for p in placements), diagnostics
    if len(phase.blocks) != 1 or phase.ambiguous_links:
        diagnostics['unlinked_or_ambiguous'] += 1
        return (seed,), diagnostics

    adjacency = {(position, allele): set()
                 for position, allele, _ in phase.marker_alleles}
    for link in phase.links:
        for left, right, _ in link.allele_pair_molecules:
            a, b = (link.left_position_0based, left), (link.right_position_0based, right)
            adjacency[a].add(b)
            adjacency[b].add(a)
    labels = {}
    for root in sorted(adjacency):
        if root in labels:
            continue
        pending = [root]
        while pending:
            node = pending.pop()
            if node in labels:
                continue
            labels[node] = root
            pending.extend(adjacency[node])
    molecule_labels = defaultdict(set)
    for position, allele, molecules in phase.marker_alleles:
        for molecule in molecules:
            molecule_labels[molecule].add(labels[position, allele])
    excluded = {molecule for _, _, molecules in phase.excluded_alleles
                for molecule in molecules}
    if incompatible_pairs is not None:
        by_label = defaultdict(set)
        for molecule, assignments in molecule_labels.items():
            if len(assignments) == 1 and molecule not in excluded:
                by_label[next(iter(assignments))].add(molecule)
        for left, right in combinations(by_label.values(), 2):
            incompatible_pairs.update(tuple(sorted((a, b)))
                for a in left for b in right if a != b)
    seed_molecule = pool.records[seed].molecule_id
    seed_labels = molecule_labels[seed_molecule]
    if len(seed_labels) != 1 or seed_molecule in excluded:
        diagnostics['unassigned_seed'] += 1
        return (seed,), diagnostics
    selected = tuple(p.read_index for p in placements
                     if molecule_labels[pool.records[p.read_index].molecule_id] == seed_labels
                     and pool.records[p.read_index].molecule_id not in excluded)
    diagnostics['partitioned'] += 1
    diagnostics['excluded_members'] += len(placements) - len(selected)
    return selected, diagnostics


def normalize(reads, profile, molecule_ids=None, *, incompatible_pairs=None):
    """Correct each seed once using immutable, phase-partitioned raw evidence.

    Broad DNA/RY discovery admits strain substitutions for *observation*; the
    existing posterior, independent-molecule and alternate-allele correction
    gates in local_template_candidate are unchanged. This does not establish
    globally phased paths or certify repeat placements.
    """
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError('molecule IDs must align one-to-one with reads')
    if any(read.qualities is None for read in reads):
        raise ValueError('phase-first normalization requires FASTQ qualities')
    if not reads:
        return [], {}
    pool = ProgressiveSequencePool.from_reads(reads, molecules)
    anchors = _anchor_index(reads, 15, 0, 8, 100)
    maximum_length = max(len(read.sequence) for read in reads)
    by_molecule = defaultdict(set)
    for index, molecule in enumerate(molecules):
        by_molecule[molecule].add(index)
    corrected = list(reads)
    counts = Counter()
    for index, seed in enumerate(reads):
        search = _CandidateDiagnostics()
        candidates = _candidate_alignments(
            seed.sequence, reads, molecules, anchors, by_molecule[molecules[index]],
            anchor_k=15, anchors_per_read=8, maximum_anchor_occurrences=100,
            minimum_anchor_matches=1, minimum_overlap=30, minimum_identity=.9,
            minimum_ry_identity=.9, position_bits=maximum_length.bit_length(),
            target_window=maximum_length, diagnostics=search,
        )
        if search.molecule_ambiguous:
            counts['ambiguous_search'] += 1
            continue
        placements = (RawPlacement(index, 0, False, 0, len(seed.sequence)),) + tuple(
            RawPlacement(c.read_index, c.offset, c.reverse, 0,
                         len(reads[c.read_index].sequence))
            for c in sorted(candidates, key=lambda c: c.read_index))
        selected, diagnostics = seed_group(pool, placements, profile, incompatible_pairs)
        counts.update(diagnostics)
        if len(selected) < 3:
            continue
        selected_set = set(selected)
        kept = [p for p in placements if p.read_index in selected_set]
        local_reads = [reads[p.read_index] for p in kept]
        local_molecules = [molecules[p.read_index] for p in kept]
        local_placements = tuple(replace(p, read_index=i) for i, p in enumerate(kept))
        _, normalized = local_template_candidate(
            local_reads, local_placements, profile, local_molecules)
        # Seed is first; do not propagate corrected bases into other neighborhoods.
        corrected[index] = normalized[0]
    counts['changed_bases'] = sum(a != b for old, new in zip(reads, corrected)
                                  for a, b in zip(old.sequence, new.sequence))
    return corrected, dict(counts)
