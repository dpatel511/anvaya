"""Research-only path-threading check on truth-known synthetic cohorts.

Origins are 0-based, half-open and used only to create/evaluate reads. They
never enter phase inference, node labeling or path construction.
"""

import json
import sys

from anvaya.exact_string_graph import assemble_exact_unitigs
from anvaya.local_overlap_templates import normalize_from_overlap_neighborhoods
from anvaya.raw_consensus import DamageProfile
from anvaya.sequences import reverse_complement

from linked_phase_guard import linked_molecule_classes, node_phase_labels
from phase_path_threading import thread_paths
from variable_length_validation import fixture


def run(seed, panel, coverage):
    references, reads, _ = fixture(seed, panel, .25, .002, coverage=coverage)
    rates = tuple(.25 * .65 ** position for position in range(5))
    profile = DamageProfile(rates, rates)
    normalized, correction = normalize_from_overlap_neighborhoods(reads, profile)
    graph = assemble_exact_unitigs(normalized)
    molecule_labels, phase = linked_molecule_classes(reads, profile)
    node_labels = node_phase_labels(graph, molecule_labels)
    paths, diagnostics = thread_paths(graph, node_labels)
    truth = []
    for path in paths:
        hits = tuple(index for index, reference in enumerate(references)
                     if path.sequence in reference
                     or reverse_complement(path.sequence) in reference)
        truth.append(hits)
    mismatches = []
    for path in paths:
        oriented = (path.sequence, reverse_complement(path.sequence))
        mismatches.append(min(
            sum(a != b for a, b in zip(sequence, reference[start:start + len(sequence)]))
            for sequence in oriented for reference in references
            for start in range(len(reference) - len(sequence) + 1)
        ))
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "reads": len(reads), "topology_nodes": len(graph.topology_sequences),
        "correction": correction, "phase": phase,
        "labeled_molecules": len(molecule_labels),
        "labeled_nodes": sum(bool(value) for value in node_labels.values()),
        "threaded_paths": len(paths),
        "threaded_lengths": sorted(len(path.sequence) for path in paths),
        "exact_reference_hits": [list(item) for item in truth],
        "best_reference_mismatches": mismatches,
        "threading_diagnostics": diagnostics,
    }


if __name__ == "__main__":
    for seed in (199001, 199002):
        for panel, coverage in (("unique", 20), ("strains", 20)):
            print(json.dumps(run(seed, panel, coverage), sort_keys=True))
