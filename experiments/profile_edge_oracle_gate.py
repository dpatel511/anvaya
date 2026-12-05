"""Synthetic-only screen for a profile-sensitive research graph edge gate.

Read origins and reference intervals are 0-based, half-open; truth scores the
output but never enters assembly. Seeds 199001/199002 are consumed development
fixtures, not fresh validation. No FASTQ dataset is read by this script.
"""

import json
from time import perf_counter

from anvaya.exact_string_graph import assemble_damage_aware_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile
from contig_growth_audit import audit
from controlled_assembly import score
from variable_length_validation import fixture


CASES = (
    ("clean_unique_20x", "unique", 0.0, 0.0, 20),
    ("damage_error_unique_2x", "unique", 0.25, 0.002, 2),
    ("damage_error_unique_20x", "unique", 0.25, 0.002, 20),
    ("damage_error_strains_20x", "strains", 0.25, 0.002, 20),
)
PROFILES = (("zero", 0.0), ("half", 0.5), ("true", 1.0), ("over", 2.0))


def run():
    for seed in (199001, 199002):
        for case, panel, damage, error_rate, coverage in CASES:
            references, reads, origins, events, _ = fixture(
                seed, panel, damage, error_rate,
                include_events=True, coverage=coverage,
            )
            for label, scale in (("ungated_true", 1.0), *PROFILES):
                rates = tuple(damage * scale * 0.65 ** position for position in range(5))
                profile = DamageProfile(rates, rates)
                started = perf_counter()
                graph, diagnostics = assemble_damage_aware_unitigs(
                    reads, profile, profile_posterior_gate=label != "ungated_true",
                )
                pool, _ = evidence_pool(reads, graph)
                elapsed = perf_counter() - started
                layout = score(
                    pool, references, origins, damage_events=events,
                    reference_ambiguous_intervals=(
                        [(0, 400, 700), (0, 1400, 1700)]
                        if panel == "repeat" else []
                    ),
                )
                physical = audit(
                    reads, origins, graph, [len(reference) for reference in references],
                    altered_indices=frozenset(index for index, *_ in events),
                )
                print(json.dumps({
                    "seed": seed,
                    "case": case,
                    "profile": label,
                    "reads": len(reads),
                    "elapsed_seconds": round(elapsed, 3),
                    "damage_directed_edges": diagnostics["damage_directed_edges"],
                    "profile_uncertain": diagnostics["candidate_classifications"].get(
                        "profile_uncertain", 0,
                    ),
                    "reduced_physical_edges": physical["reduced_physical_edges"],
                    "origin_inconsistent_edges": physical["origin_inconsistent_edges"],
                    "connected_physical_pairs": physical["physical_pairs_graph_connected"],
                    "physical_overlap_pairs": physical["physical_overlap_pairs"],
                    "unitig_n50": physical["graph_unitig_n50"],
                    "layout_n50": layout["n50"],
                    "unique_reference_bases": layout["resolved_unique_reference_bases"],
                    "discordant_reference_bases": layout[
                        "nonduplicated_accuracy_discordant_reference_bases"
                    ],
                    "diagnostic_mosaic_contigs": layout["diagnostic_mosaic_contigs"],
                }, sort_keys=True), flush=True)


if __name__ == "__main__":
    run()
