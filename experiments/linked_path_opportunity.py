"""Synthetic opportunity check for existing graph-level molecular phase evidence.

Simulation truth is used to generate reads only; phase projection is truth-blind.
Read origins are 0-based, half-open and never passed to the phase algorithm.
"""

import json
import sys

from anvaya.exact_string_graph import (
    _canonical_groups, assemble_damage_aware_unitigs, assemble_exact_unitigs,
)
from anvaya.phase_graph import phase_graph_components
from anvaya.raw_consensus import DamageProfile

from variable_length_validation import fixture


def run(seed, panel, coverage, damage=.25, error=.002):
    _, reads, _ = fixture(seed, panel, damage, error, coverage=coverage)
    rates = tuple(damage * .65 ** position for position in range(5))
    profile = DamageProfile(rates, rates)
    graph = (
        assemble_damage_aware_unitigs(reads, profile)[0]
        if damage or error else assemble_exact_unitigs(reads)
    )
    sequences, raw_groups = _canonical_groups(reads)
    groups = dict(zip(sequences, raw_groups))
    edges = {(edge.source, edge.target): edge for edge in graph.reduced_edges}
    components = phase_graph_components(
        reads, list(range(len(reads))), graph.topology_sequences,
        groups, edges, profile,
    )
    phased = [component.phase.phase for component in components
              if component.phase is not None]
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "components": len(components),
        "coordinate_consistent_components": len(phased),
        "variable_sites": sum(len(item.variable_positions_0based) for item in phased),
        "linked_site_pairs": sum(len(item.links) for item in phased),
        "ambiguous_site_pairs": sum(len(item.ambiguous_links) for item in phased),
        "multi_site_phase_blocks": sum(
            len(block) > 1 for item in phased for block in item.blocks
        ),
    }


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 199001
    for panel, coverage in (("unique", 2), ("unique", 20), ("strains", 20)):
        print(json.dumps(run(seed, panel, coverage), sort_keys=True))
