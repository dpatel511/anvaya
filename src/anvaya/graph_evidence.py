"""Research-only exact graph output with raw evidence kept on graph segments."""

import csv
from collections import Counter, defaultdict
from typing import TextIO

from anvaya.exact_string_graph import (
    ExactStringGraph, UnitigEvidencePool, _mirror, evidence_pool,
)
from anvaya.overlap_progressive import ProgressiveSequencePool, SequenceRecord, SequenceState
from anvaya.raw_consensus import DamageProfile, RawPlacement, project_raw_consensus
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def _oriented(sequences: tuple[str, ...], node: tuple[int, bool]) -> str:
    sequence = sequences[node[0]]
    return reverse_complement(sequence) if node[1] else sequence


def graph_base_evidence(
    graph: ExactStringGraph, reads: list[Read], molecule_ids: list[int] | None = None,
) -> dict:
    """Count raw molecules at matching overlap bases, without path ownership.

    Coordinates are 0-based within canonical topology segments. A read base with
    placements in different graph-base classes remains unresolved. This is an
    evidence ledger, not a sequence correction or a linear contig. Corrected
    overlap positions remain separate graph bases for later likelihood analysis.
    """
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")

    lengths = tuple(map(len, graph.topology_sequences))
    starts = [0]
    for length in lengths:
        starts.append(starts[-1] + length)
    parent = {}
    parity = {}
    size = {}

    def find(position):
        if position not in parent:
            return position, 0
        if parent[position] != position:
            root, up = find(parent[position])
            parity[position] ^= up
            parent[position] = root
        return parent[position], parity[position]

    def join(left, right, complement):
        left_root, left_flip = find(left)
        right_root, right_flip = find(right)
        if left_root == right_root:
            if left_flip ^ right_flip != complement:
                raise ValueError("exact links imply contradictory base orientation")
            return
        if size.get(left_root, 1) < size.get(right_root, 1):
            left_root, right_root = right_root, left_root
        parent.setdefault(left_root, left_root)
        parity.setdefault(left_root, 0)
        parent[right_root] = left_root
        parity[right_root] = left_flip ^ right_flip ^ complement
        size[left_root] = size.get(left_root, 1) + size.get(right_root, 1)
        size.pop(right_root, None)

    emitted = set()
    correction_conflicts = 0
    for edge in graph.reduced_edges:
        source, target = edge.source, edge.target
        mirror = ((target[0], not target[1]), (source[0], not source[1]))
        if (source, target) in emitted or mirror in emitted:
            continue
        emitted.add((source, target))
        source_seq = _oriented(graph.topology_sequences, source)
        target_seq = _oriented(graph.topology_sequences, target)
        if not 0 < edge.overlap < min(len(source_seq), len(target_seq)):
            raise ValueError("graph link has invalid proper-overlap geometry")
        corrections = dict(edge.corrections)
        if len(corrections) != len(edge.corrections):
            raise ValueError("graph link has duplicate correction positions")
        for position, base in corrections.items():
            target_position = position - (len(source_seq) - edge.overlap)
            if (
                not 0 <= target_position < edge.overlap
                or source_seq[position] == target_seq[target_position]
                or base not in (source_seq[position], target_seq[target_position])
            ):
                raise ValueError("graph correction disagrees with overlap geometry")
        for index in range(edge.overlap):
            source_oriented_position = len(source_seq) - edge.overlap + index
            if source_seq[source_oriented_position] != target_seq[index]:
                if source_oriented_position not in corrections:
                    raise ValueError("graph link has an unexplained overlap mismatch")
                correction_conflicts += 1
                continue
            source_position = lengths[source[0]] - edge.overlap + index
            target_position = index
            if source[1]:
                source_position = lengths[source[0]] - 1 - source_position
            if target[1]:
                target_position = lengths[target[0]] - 1 - target_position
            join(
                starts[source[0]] + source_position,
                starts[target[0]] + target_position,
                source[1] ^ target[1],
            )

    by_read = defaultdict(list)
    for placement in graph.evidence_placements:
        raw_index = placement.raw_index
        if not 0 <= raw_index < len(reads):
            raise ValueError("graph evidence references an unknown raw read")
        raw = reads[raw_index].sequence
        segment = graph.topology_sequences[placement.topology_node]
        oriented = reverse_complement(raw) if placement.reverse else raw
        if (
            not 0 <= placement.offset <= len(segment) - len(raw)
            or segment[placement.offset:placement.offset + len(raw)] != oriented
        ):
            raise ValueError("raw evidence disagrees with its graph placement")
        by_read[raw_index].append(placement)
    if set(by_read) != set(range(len(reads))):
        raise ValueError("graph is missing raw-read evidence")

    observations = defaultdict(dict)
    unresolved = 0
    unresolved_reads = set()
    unresolved_by_read = Counter()
    unresolved_positions = defaultdict(list)
    represented = 0
    for raw_index, placements in by_read.items():
        raw = reads[raw_index].sequence
        for raw_position, base in enumerate(raw):
            if base not in "ACGT":
                continue
            represented += 1
            candidates = set()
            for placement in placements:
                segment_position = placement.offset + (
                    len(raw) - 1 - raw_position if placement.reverse else raw_position
                )
                root, flip = find(starts[placement.topology_node] + segment_position)
                root_base = reverse_complement(base) if placement.reverse ^ flip else base
                candidates.add((root, root_base))
            if len(candidates) != 1:
                unresolved += 1
                unresolved_reads.add(raw_index)
                unresolved_by_read[raw_index] += 1
                unresolved_positions[raw_index].append(raw_position)
                continue
            root, root_base = next(iter(candidates))
            molecule = molecules[raw_index]
            previous = observations[root].get(molecule)
            if previous is None:
                observations[root][molecule] = root_base
            elif previous != root_base:
                observations[root][molecule] = "N"

    return {
        "molecule_bases": dict(observations),
        "unresolved_read_bases": unresolved,
        "unresolved_raw_indices": tuple(sorted(unresolved_reads)),
        "unresolved_read_base_counts": dict(sorted(unresolved_by_read.items())),
        "unresolved_read_positions_0based": {
            raw_index: tuple(positions)
            for raw_index, positions in sorted(unresolved_positions.items())
        },
        "represented_read_bases": represented,
        "correction_conflict_positions": correction_conflicts,
    }


def call_graph_conflicts(
    graph: ExactStringGraph, reads: list[Read], profile: DamageProfile,
    molecule_ids: list[int] | None = None,
) -> tuple[dict, ...]:
    """Call corrected-edge overlap sites from raw molecules without editing graph paths.

    Site positions are 0-based on canonical topology segments. An ``N`` call
    means the existing conservative raw-consensus gate abstained. Raw bases with
    unresolved alternative graph placements never vote on a conflict.
    """
    ledger = graph_base_evidence(graph, reads, molecule_ids)
    unresolved_positions = {
        raw_index: set(positions)
        for raw_index, positions in ledger["unresolved_read_positions_0based"].items()
    }
    original = ProgressiveSequencePool.from_reads(reads, molecule_ids)
    by_node = defaultdict(list)
    for placement in graph.evidence_placements:
        by_node[placement.topology_node].append(placement)

    def site_placements(node, canonical_position):
        node_index, node_reverse = node
        for placement in by_node[node_index]:
            raw = reads[placement.raw_index]
            oriented_position = canonical_position - placement.offset
            if not 0 <= oriented_position < len(raw.sequence):
                continue
            raw_position = (
                len(raw.sequence) - 1 - oriented_position
                if placement.reverse else oriented_position
            )
            if raw_position in unresolved_positions.get(placement.raw_index, ()):
                continue
            reverse = placement.reverse ^ node_reverse
            full_offset = -(
                len(raw.sequence) - 1 - raw_position if reverse else raw_position
            )
            yield RawPlacement(
                placement.raw_index, full_offset, reverse, raw_position,
                raw_position + 1,
            )

    emitted = set()
    calls = []
    for edge in graph.reduced_edges:
        source, target = edge.source, edge.target
        mirror = ((target[0], not target[1]), (source[0], not source[1]))
        if (source, target) in emitted or mirror in emitted:
            continue
        emitted.add((source, target))
        source_length = len(graph.topology_sequences[source[0]])
        target_length = len(graph.topology_sequences[target[0]])
        for source_oriented_position, proposed in edge.corrections:
            target_oriented_position = source_oriented_position - edge.shift
            source_position = (
                source_length - 1 - source_oriented_position
                if source[1] else source_oriented_position
            )
            target_position = (
                target_length - 1 - target_oriented_position
                if target[1] else target_oriented_position
            )
            placements = tuple(sorted(set(
                (*site_placements(source, source_position),
                 *site_placements(target, target_position))
            ), key=lambda item: (item.read_index, item.offset, item.reverse)))
            site = Read("graph_conflict", "N")
            derived = SequenceRecord(
                index=0, molecule_id=-1, raw=site, current=site,
                state=SequenceState.EXTENDED_CONTIG,
                raw_placements=placements,
            )
            output, diagnostics = project_raw_consensus(
                UnitigEvidencePool(original.records, (derived,)), profile,
            )
            calls.append({
                "source_node": source,
                "source_position_0based": source_position,
                "target_node": target,
                "target_position_0based": target_position,
                "edge_proposed_base": proposed,
                "called_base": output[0].sequence,
                "raw_placements": len(placements),
                "covered": bool(diagnostics.covered_sites),
            })
    return tuple(calls)


def select_linear_paths(
    graph: ExactStringGraph, reads: list[Read], molecule_ids: list[int] | None = None,
) -> dict:
    """Keep a unitig linear only when all its raw evidence has one path owner."""
    if any(edge.corrections for edge in graph.reduced_edges):
        raise ValueError("corrected overlaps need a separate graph representation")
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")

    raw_by_node: dict[int, set[int]] = defaultdict(set)
    for placement in graph.evidence_placements:
        if not 0 <= placement.raw_index < len(reads):
            raise ValueError("graph evidence references an unknown raw read")
        segment = graph.topology_sequences[placement.topology_node]
        raw = reads[placement.raw_index].sequence
        oriented = reverse_complement(raw) if placement.reverse else raw
        if segment[placement.offset:placement.offset + len(raw)] != oriented:
            raise ValueError("raw evidence disagrees with its graph placement")
        raw_by_node[placement.topology_node].add(placement.raw_index)
    graph_reads = {placement.raw_index for placement in graph.evidence_placements}
    if graph_reads != set(range(len(reads))):
        raise ValueError("graph is missing raw-read evidence")

    _, diagnostics = evidence_pool(reads, graph, molecules)
    ambiguous = set(diagnostics["ambiguous_raw_indices"])
    if diagnostics["missing_raw_indices"]:
        raise ValueError("raw evidence cannot be projected onto graph paths")
    edges = {(edge.source, edge.target) for edge in graph.reduced_edges}
    eligible, unresolved, reasons = [], [], {}
    for index, unitig in enumerate(graph.unitigs):
        nodes = [node for node, reverse, _ in unitig.layout]
        if any(raw_by_node[node] & ambiguous for node in nodes):
            reason = "ambiguous_raw_placement"
        elif len(unitig.layout) > 1 and (
            (unitig.layout[-1][0], unitig.layout[-1][1]),
            (unitig.layout[0][0], unitig.layout[0][1]),
        ) in edges:
            reason = "cycle"
        else:
            supporting = {molecules[raw] for node in nodes for raw in raw_by_node[node]}
            if len(supporting) < 2:
                reason = "insufficient_molecules"
            elif any(
                len({molecules[raw] for node in (left[0], right[0])
                     for raw in raw_by_node[node]}) < 2
                for left, right in zip(unitig.layout, unitig.layout[1:])
            ):
                reason = "insufficient_edge_support"
            else:
                reason = None
        if reason is None:
            eligible.append(index)
        else:
            unresolved.append(index)
            reasons[index] = reason
    return {
        "eligible_unitig_indices": tuple(eligible),
        "unresolved_unitig_indices": tuple(unresolved),
        "reasons": reasons,
        "graph_placed_reads": len(graph_reads),
    }


def write_exact_graph(
    graph: ExactStringGraph, reads: list[Read], gfa: TextIO, placements: TextIO,
    eligible_unitig_indices: tuple[int, ...] = (), molecule_ids: list[int] | None = None,
) -> None:
    """Write GFA1 exact links and a 0-based raw-placement TSV; never choose branches."""
    selected = select_linear_paths(graph, reads, molecule_ids)
    if len(eligible_unitig_indices) != len(set(eligible_unitig_indices)) or not set(
        eligible_unitig_indices
    ).issubset(selected["eligible_unitig_indices"]):
        raise ValueError("requested path lacks unambiguous graph evidence")
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    sequences = graph.topology_sequences
    edges = {(edge.source, edge.target): edge for edge in graph.reduced_edges}
    gfa.write("H\tVN:Z:1.0\n")
    for index, sequence in enumerate(sequences, start=1):
        gfa.write(f"S\tn{index}\t{sequence}\n")
    emitted = set()
    for edge in graph.reduced_edges:
        source, target = edge.source, edge.target
        mirror = ((target[0], not target[1]), (source[0], not source[1]))
        if mirror not in edges:
            raise ValueError("exact graph is missing a reverse-complement edge")
        if (source, target) in emitted or mirror in emitted:
            continue
        if _oriented(sequences, source)[-edge.overlap:] != _oriented(
            sequences, target
        )[:edge.overlap]:
            raise ValueError("exact graph link has inconsistent overlap sequence")
        gfa.write(
            f"L\tn{source[0] + 1}\t{'-' if source[1] else '+'}"
            f"\tn{target[0] + 1}\t{'-' if target[1] else '+'}\t{edge.overlap}M\n"
        )
        emitted.add((source, target))

    for index in eligible_unitig_indices:
        unitig = graph.unitigs[index]
        layout = unitig.layout
        spelled = _oriented(sequences, layout[0][:2])
        for left, right in zip(layout, layout[1:]):
            edge = edges.get((left[:2], right[:2]))
            if edge is None or right[2] - left[2] != edge.shift:
                raise ValueError("unitig path disagrees with exact graph links")
            spelled += _oriented(sequences, right[:2])[edge.overlap:]
        if spelled != unitig.sequence:
            raise ValueError("unitig path does not spell its declared sequence")
        path = ",".join(
            f"n{node + 1}{'-' if reverse else '+'}"
            for node, reverse, _ in layout
        )
        gfa.write(f"P\tunitig_{index + 1}\t{path}\t*\n")

    _write_raw_placements(graph, reads, placements, molecules)


def _write_raw_placements(graph, reads, placements, molecules):
    writer = csv.writer(placements, delimiter="\t", lineterminator="\n")
    writer.writerow((
        "raw_index", "read_name", "molecule_id", "segment_id", "strand",
        "offset_0based", "read_start_0based", "read_stop_exclusive",
    ))
    for placement in graph.evidence_placements:
        raw = reads[placement.raw_index]
        writer.writerow((
            placement.raw_index, raw.name, molecules[placement.raw_index],
            f"n{placement.topology_node + 1}", "-" if placement.reverse else "+",
            placement.offset, 0, len(raw.sequence),
        ))


def write_damage_graph(
    graph: ExactStringGraph, reads: list[Read], profile: DamageProfile,
    gfa: TextIO, placements: TextIO, conflicts: TextIO,
    molecule_ids: list[int] | None = None,
) -> None:
    """Export raw graph nodes and mismatch-aware GFA1 links, without path claims."""
    calls = call_graph_conflicts(graph, reads, profile, molecule_ids)
    sequences = graph.topology_sequences
    edges = {(edge.source, edge.target): edge for edge in graph.reduced_edges}
    gfa.write("H\tVN:Z:1.0\n")
    for index, sequence in enumerate(sequences, start=1):
        gfa.write(f"S\tn{index}\t{sequence}\n")
    emitted = set()
    for edge in graph.reduced_edges:
        source, target = edge.source, edge.target
        mirror = ((target[0], not target[1]), (source[0], not source[1]))
        if mirror not in edges:
            raise ValueError("damage graph is missing a reverse-complement edge")
        if edges[mirror] != _mirror(edge, sequences):
            raise ValueError("damage graph has an inconsistent reverse-complement edge")
        if (source, target) in emitted or mirror in emitted:
            continue
        left = _oriented(sequences, source)[-edge.overlap:]
        right = _oriented(sequences, target)[:edge.overlap]
        if edge.corrections:
            runs = []
            for a, b in zip(left, right):
                operation = "=" if a == b else "X"
                if runs and runs[-1][1] == operation:
                    runs[-1] = (runs[-1][0] + 1, operation)
                else:
                    runs.append((1, operation))
            cigar = "".join(f"{length}{operation}" for length, operation in runs)
        else:
            cigar = f"{edge.overlap}M"
        gfa.write(
            f"L\tn{source[0] + 1}\t{'-' if source[1] else '+'}"
            f"\tn{target[0] + 1}\t{'-' if target[1] else '+'}"
            f"\t{cigar}\tNM:i:{len(edge.corrections)}\n"
        )
        emitted.add((source, target))

    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    _write_raw_placements(graph, reads, placements, molecules)
    writer = csv.writer(conflicts, delimiter="\t", lineterminator="\n")
    writer.writerow((
        "source_segment", "source_strand", "source_position_0based",
        "target_segment", "target_strand", "target_position_0based",
        "edge_proposed_base", "called_base", "raw_placements", "covered",
    ))
    for call in calls:
        source, target = call["source_node"], call["target_node"]
        writer.writerow((
            f"n{source[0] + 1}", "-" if source[1] else "+",
            call["source_position_0based"],
            f"n{target[0] + 1}", "-" if target[1] else "+",
            call["target_position_0based"],
            call["edge_proposed_base"], call["called_base"],
            call["raw_placements"], int(call["covered"]),
        ))
