"""Research-only, ungapped candidate placements onto raw string-graph nodes.

Offsets and mismatch positions are 0-based. Candidates are not graph evidence:
an isolated damage-compatible match does not establish molecule ownership.
"""

from collections import defaultdict
from dataclasses import dataclass

from anvaya.exact_string_graph import ExactStringGraph
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


@dataclass(frozen=True, slots=True)
class DamagePlacement:
    raw_index: int
    topology_node: int
    reverse: bool
    offset: int
    mismatch_raw_positions: tuple[int, ...]


def _compatible(
    read: Read, node: str, offset: int, reverse: bool, profile: DamageProfile,
) -> tuple[int, ...] | None:
    length = len(read.sequence)
    if not 0 <= offset <= len(node) - length:
        return None
    oriented = reverse_complement(read.sequence) if reverse else read.sequence
    mismatches = []
    for position, (observed_oriented, latent_oriented) in enumerate(
        zip(oriented, node[offset:offset + length])
    ):
        if observed_oriented == latent_oriented:
            continue
        raw_position = length - 1 - position if reverse else position
        observed = read.sequence[raw_position]
        latent = reverse_complement(latent_oriented) if reverse else latent_oriented
        if read.qualities is None or read.qualities[raw_position] < 20:
            return None
        rate = (
            profile.five_prime_ct[raw_position]
            if latent == "C" and observed == "T"
            and raw_position < len(profile.five_prime_ct)
            else profile.three_prime_ga[length - 1 - raw_position]
            if latent == "G" and observed == "A"
            and length - 1 - raw_position < len(profile.three_prime_ga)
            else 0
        )
        if rate <= 0:
            return None
        mismatches.append(raw_position)
    return tuple(sorted(mismatches)) if mismatches else None


def candidate_damage_placements(
    reads: list[Read], topology_sequences: tuple[str, ...],
    profile: DamageProfile,
) -> tuple[DamagePlacement, ...]:
    """Enumerate every full-read placement with only profile-compatible damage.

    An intact internal seed indexes nodes when one exists. A read whose profile
    spans its whole length falls back to exhaustive search, preserving recall.
    This bounded research routine has no occurrence cap or ownership decision.
    """
    indexes = {}
    found = []
    left = len(profile.five_prime_ct)
    right = len(profile.three_prime_ga)
    for raw_index, read in enumerate(reads):
        length = len(read.sequence)
        if not length:
            continue
        for reverse in (False, True):
            oriented = reverse_complement(read.sequence) if reverse else read.sequence
            interior_start = right if reverse else left
            interior_stop = length - (left if reverse else right)
            seed_length = min(15, interior_stop - interior_start)
            if seed_length > 0:
                if seed_length not in indexes:
                    index = defaultdict(list)
                    for node_index, node in enumerate(topology_sequences):
                        for position in range(len(node) - seed_length + 1):
                            index[node[position:position + seed_length]].append(
                                (node_index, position)
                            )
                    indexes[seed_length] = index
                seed_start = interior_start + (interior_stop - interior_start - seed_length) // 2
                seed = oriented[seed_start:seed_start + seed_length]
                candidates = (
                    (node_index, position - seed_start)
                    for node_index, position in indexes[seed_length].get(seed, ())
                )
            else:
                candidates = (
                    (node_index, offset)
                    for node_index, node in enumerate(topology_sequences)
                    for offset in range(len(node) - length + 1)
                )
            for node_index, offset in candidates:
                mismatches = _compatible(
                    read, topology_sequences[node_index], offset, reverse, profile,
                )
                if mismatches:
                    found.append(DamagePlacement(
                        raw_index, node_index, reverse, offset, mismatches,
                    ))
    return tuple(sorted(set(found), key=lambda item: (
        item.raw_index, item.topology_node, item.reverse, item.offset,
    )))


def topology_consistent_placements(
    graph: ExactStringGraph, reads: list[Read],
    candidates: tuple[DamagePlacement, ...],
) -> tuple[DamagePlacement, ...]:
    """Retain candidates at the read's unique existing unitig coordinate.

    Unitig offsets are 0-based. This qualifies an alternative observation,
    not a new molecule or a branch assignment. Disconnected or branched
    projections cannot establish a common coordinate.
    """
    by_node = defaultdict(list)
    for unitig_index, unitig in enumerate(graph.unitigs):
        for node, reverse, offset in unitig.layout:
            by_node[node].append((unitig_index, reverse, offset))

    def projections(placement):
        raw_length = len(reads[placement.raw_index].sequence)
        node_length = len(graph.topology_sequences[placement.topology_node])
        return {
            (
                unitig_index,
                placement.reverse ^ node_reverse,
                unitig_offset + (
                    node_length - placement.offset - raw_length
                    if node_reverse else placement.offset
                ),
            )
            for unitig_index, node_reverse, unitig_offset
            in by_node[placement.topology_node]
        }

    exact = defaultdict(set)
    for placement in graph.evidence_placements:
        exact[placement.raw_index].update(projections(placement))
    return tuple(
        candidate for candidate in candidates
        if len(exact[candidate.raw_index]) == 1
        and projections(candidate) == exact[candidate.raw_index]
    )
