"""Truth-known synthetic audit of physical overlap versus graph connectivity.

All reference intervals are 0-based, half-open. This script never reads FASTQ.
The junction-support candidate below failed accuracy and is not an assembler route.
"""

import json
import sys
from collections import Counter, defaultdict
from dataclasses import replace

from anvaya.exact_string_graph import (
    _unitigs, assemble_damage_aware_unitigs, assemble_exact_unitigs, evidence_pool,
)
from anvaya.overlap_assembly import _n50
from anvaya.raw_consensus import DamageProfile
from anvaya.sequences import reverse_complement
from variable_length_validation import fixture
from controlled_assembly import score


def _roots(count, pairs):
    parent = list(range(count))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for left, right in pairs:
        parent[find(right)] = find(left)
    return tuple(find(index) for index in range(count))


def audit(reads, origins, graph, reference_lengths, minimum_overlap=30,
          altered_indices=frozenset()):
    """Compare reference overlaps, including containments, with graph connectivity."""
    pairs = []
    for left, (left_ref, left_start, left_stop, _) in enumerate(origins):
        for right in range(left + 1, len(origins)):
            right_ref, right_start, right_stop, _ = origins[right]
            if left_ref != right_ref:
                continue
            overlap = min(left_stop, right_stop) - max(left_start, right_start)
            if overlap >= minimum_overlap:
                pairs.append((left, right))

    truth_roots = _roots(len(reads), pairs)
    truth_components = {}
    for index, root in enumerate(truth_roots):
        reference, start, stop, _ = origins[index]
        previous = truth_components.get(root)
        truth_components[root] = (
            reference,
            min(start, previous[1]) if previous else start,
            max(stop, previous[2]) if previous else stop,
        )

    by_node = [[] for _ in graph.topology_sequences]
    for placement in graph.evidence_placements:
        by_node[placement.topology_node].append(placement.raw_index)
    graph_pairs = []
    for occupants in by_node:
        graph_pairs.extend((occupants[0], other) for other in occupants[1:])
    for edge in graph.reduced_edges:
        source, target = edge.source[0], edge.target[0]
        graph_pairs.append((by_node[source][0], by_node[target][0]))
    graph_roots = _roots(len(reads), graph_pairs)

    node_origin = {}
    node_read = {}
    for placement in graph.evidence_placements:
        if (
            placement.offset == 0
            and len(reads[placement.raw_index].sequence)
            == len(graph.topology_sequences[placement.topology_node])
        ):
            node_origin.setdefault(placement.topology_node, (
                origins[placement.raw_index], placement.reverse,
            ))
            node_read.setdefault(placement.topology_node, placement.raw_index)
    outgoing = Counter(edge.source for edge in graph.reduced_edges)
    branches = {node for node, degree in outgoing.items() if degree > 1}
    branch_edges = [edge for edge in graph.reduced_edges if edge.source in branches]
    true_edges = false_edges = 0
    emitted = set()
    for edge in graph.reduced_edges:
        physical = min(
            (edge.source, edge.target),
            ((edge.target[0], not edge.target[1]),
             (edge.source[0], not edge.source[1])),
        )
        if physical in emitted:
            continue
        emitted.add(physical)
        (source_ref, source_start, source_stop, source_reverse), source_placement_reverse = (
            node_origin[edge.source[0]]
        )
        (target_ref, target_start, target_stop, target_reverse), target_placement_reverse = (
            node_origin[edge.target[0]]
        )
        source_flip = source_reverse ^ source_placement_reverse ^ edge.source[1]
        target_flip = target_reverse ^ target_placement_reverse ^ edge.target[1]
        source_coordinate = (
            reference_lengths[source_ref] - source_stop if source_flip else source_start
        )
        target_coordinate = (
            reference_lengths[target_ref] - target_stop if target_flip else target_start
        )
        if (
            source_ref == target_ref and source_flip == target_flip
            and target_coordinate - source_coordinate == edge.shift
        ):
            true_edges += 1
        else:
            false_edges += 1

    return {
        "reads": len(reads),
        "physical_overlap_pairs": len(pairs),
        "physical_components": len(truth_components),
        "physical_span_n50": _n50([
            stop - start for _, start, stop in truth_components.values()
        ]),
        "physical_pairs_graph_connected": sum(
            graph_roots[left] == graph_roots[right] for left, right in pairs
        ),
        "graph_components": len(set(graph_roots)),
        "graph_unitigs": len(graph.unitigs),
        "graph_unitig_n50": _n50([len(unitig.sequence) for unitig in graph.unitigs]),
        "reduced_physical_edges": len(graph.reduced_edges) // 2,
        "branch_oriented_ends": len(branches),
        "branch_edges_touching_altered_read": sum(
            node_read[edge.source[0]] in altered_indices
            or node_read[edge.target[0]] in altered_indices
            for edge in branch_edges
        ),
        "branch_directed_edges": len(branch_edges),
        "origin_consistent_edges": true_edges,
        "origin_inconsistent_edges": false_edges,
    }


def solid_read_indices(reads, k=15):
    """Select reads whose every k-mer occurs in another raw molecule."""
    words = [
        {min(read.sequence[position:position + k],
             reverse_complement(read.sequence[position:position + k]))
         for position in range(len(read.sequence) - k + 1)}
        for read in reads
    ]
    counts = Counter(word for read_words in words for word in read_words)
    return [index for index, read_words in enumerate(words)
            if read_words and all(counts[word] >= 2 for word in read_words)]


def supported_branch_candidate(reads, graph):
    """Rejected diagnostic: project a backbone without altering the original graph."""
    placements = defaultdict(list)
    for placement in graph.evidence_placements:
        placements[placement.topology_node].append(placement)
    outgoing = defaultdict(list)
    for edge in graph.reduced_edges:
        source_end = len(graph.topology_sequences[edge.source[0]])
        target_length = len(graph.topology_sequences[edge.target[0]])
        support = set()
        for placement in placements[edge.target[0]]:
            raw_length = len(reads[placement.raw_index].sequence)
            target_start = (
                target_length - placement.offset - raw_length
                if edge.target[1] else placement.offset
            )
            start = edge.shift + target_start
            if start < source_end < start + raw_length:
                support.add(placement.raw_index)
        outgoing[edge.source].append((edge, len(support)))

    def physical(edge):
        return min(
            (edge.source, edge.target),
            ((edge.target[0], not edge.target[1]),
             (edge.source[0], not edge.source[1])),
        )

    weak, strong = set(), set()
    one_supported_choice = 0
    for choices in outgoing.values():
        if len(choices) < 2:
            continue
        supported = [edge for edge, count in choices if count >= 2]
        if len(supported) == 1:
            one_supported_choice += 1
            strong.add(physical(supported[0]))
            weak.update(physical(edge) for edge, count in choices if count < 2)
    removed = weak - strong
    retained = {
        (edge.source, edge.target): edge for edge in graph.reduced_edges
        if physical(edge) not in removed
    }
    return replace(
        graph,
        reduced_edges=tuple(sorted(retained.values(),
                                   key=lambda edge: (edge.source, edge.target))),
        unitigs=_unitigs(graph.topology_sequences, retained),
    ), len(removed), one_supported_choice


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 199001
    for coverage, panel in (
        (2, "unique"), (5, "unique"), (20, "unique"),
        (20, "repeat"), (20, "strains"),
    ):
        for damage, error_rate in ((0., 0.), (0., .002), (.25, 0.), (.25, .002)):
            references, reads, origins, events, errors = fixture(
                seed, panel, damage, error_rate, coverage=coverage,
                include_events=True,
            )
            if damage or error_rate:
                rates = tuple(damage * .65 ** position for position in range(5))
                graph, _ = assemble_damage_aware_unitigs(
                    reads, DamageProfile(rates, rates),
                )
            else:
                graph = assemble_exact_unitigs(reads)
            print(json.dumps({
                "seed": seed, "coverage": coverage, "panel": panel, "damage": damage,
                "error_rate": error_rate,
                **audit(reads, origins, graph, tuple(map(len, references)),
                        altered_indices={index for index, *_ in (*events, *errors)}),
            }))
            if damage or error_rate:
                backbone, removed, choices = supported_branch_candidate(reads, graph)
                baseline_pool, _ = evidence_pool(reads, graph)
                backbone_pool, _ = evidence_pool(reads, backbone)
                ambiguous = (
                    [(0, 400, 700), (0, 1400, 1700)] if panel == "repeat" else []
                )
                baseline_score = score(
                    baseline_pool, references, origins, damage_events=events,
                    reference_ambiguous_intervals=ambiguous,
                )
                backbone_score = score(
                    backbone_pool, references, origins, damage_events=events,
                    reference_ambiguous_intervals=ambiguous,
                )
                print(json.dumps({
                    "seed": seed, "coverage": coverage, "panel": panel,
                    "damage": damage, "error_rate": error_rate,
                    "supported_branch_candidate": True,
                    "one_supported_choice": choices,
                    "removed_physical_edges": removed,
                    "baseline_n50": baseline_score["n50"],
                    "candidate_n50": backbone_score["n50"],
                    "baseline_resolved_reference_bases": baseline_score[
                        "resolved_unique_reference_bases"
                    ],
                    "candidate_resolved_reference_bases": backbone_score[
                        "resolved_unique_reference_bases"
                    ],
                    "baseline_discordant_reference_bases": baseline_score[
                        "nonduplicated_accuracy_discordant_reference_bases"
                    ],
                    "candidate_discordant_reference_bases": backbone_score[
                        "nonduplicated_accuracy_discordant_reference_bases"
                    ],
                }))
                altered = {index for index, *_ in (*events, *errors)}
                pristine = [index for index in range(len(reads)) if index not in altered]
                pristine_graph = assemble_exact_unitigs([reads[index] for index in pristine])
                print(json.dumps({
                    "seed": seed, "coverage": coverage, "panel": panel, "damage": damage,
                    "error_rate": error_rate, "oracle_pristine_only": True,
                    **audit(
                        [reads[index] for index in pristine],
                        [origins[index] for index in pristine],
                        pristine_graph, tuple(map(len, references)),
                    ),
                }))
                solid = solid_read_indices(reads)
                if solid:
                    solid_graph = assemble_exact_unitigs([reads[index] for index in solid])
                    print(json.dumps({
                        "seed": seed, "coverage": coverage, "panel": panel,
                        "damage": damage,
                        "error_rate": error_rate, "solid_k15_only": True,
                        "altered_selected": len(set(solid) & altered),
                        "selected_by_reference": [
                            sum(origins[index][0] == reference for index in solid)
                            for reference in range(len(references))
                        ],
                        **audit(
                            [reads[index] for index in solid],
                            [origins[index] for index in solid],
                            solid_graph, tuple(map(len, references)),
                        ),
                    }))
