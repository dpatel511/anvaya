"""Oracle-placement ceiling for research-only local templates; never a CLI route.

Simulator origins supply 0-based, half-open placements and strain membership.
They are unavailable to a real assembler, so gains here are not validation.
"""

import json
import sys

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.local_templates import local_template_candidate, normalize_on_exact_unitigs
from anvaya.local_overlap_templates import normalize_from_overlap_neighborhoods
from anvaya.overlap_assembly import _n50
from anvaya.raw_consensus import DamageProfile, RawPlacement
from anvaya.sequences import reverse_complement

from variable_length_validation import fixture
from controlled_assembly import score
from contig_growth_audit import audit
from linked_phase_guard import guarded_candidate


def run(seed, panel, coverage, mode="oracle"):
    references, reads, origins = fixture(
        seed, panel, .25, .002, coverage=coverage,
    )
    profile = DamageProfile(
        tuple(.25 * .65 ** position for position in range(5)),
        tuple(.25 * .65 ** position for position in range(5)),
    )
    placement_counts = {}
    if mode == "exact_unitigs":
        normalized, placement_counts = normalize_on_exact_unitigs(reads, profile)
        statuses = placement_counts["site_statuses"]
    elif mode in ("overlap_neighborhoods", "guarded_overlap_neighborhoods"):
        normalized, placement_counts = normalize_from_overlap_neighborhoods(
            reads, profile,
        )
        statuses = {}
    elif mode == "oracle":
        normalized = list(reads)
        statuses = {}
        for reference_index in range(len(references)):
            indices = [index for index, origin in enumerate(origins)
                       if origin[0] == reference_index]
            local = [reads[index] for index in indices]
            placements = tuple(
                RawPlacement(local_index, origins[index][1], origins[index][3],
                             0, len(reads[index].sequence))
                for local_index, index in enumerate(indices)
            )
            calls, corrected = local_template_candidate(local, placements, profile)
            for index, read in zip(indices, corrected):
                normalized[index] = read
            for call in calls:
                statuses[call.status] = statuses.get(call.status, 0) + 1
    else:
        raise ValueError("unknown placement mode")

    def errors(records):
        count = 0
        for read, (reference_index, start, stop, reverse) in zip(records, origins):
            truth = references[reference_index][start:stop]
            if reverse:
                truth = reverse_complement(truth)
            count += sum(a != b for a, b in zip(read.sequence, truth))
        return count

    baseline = assemble_exact_unitigs(reads)
    if mode == "guarded_overlap_neighborhoods":
        candidate, phase_counts = guarded_candidate(reads, normalized, profile)
        placement_counts.update(phase_counts)
    else:
        candidate = assemble_exact_unitigs(normalized)
    baseline_pool, _ = evidence_pool(reads, baseline)
    candidate_pool, _ = evidence_pool(normalized, candidate)
    ambiguous = [(0, 400, 700), (0, 1400, 1700)] if panel == "repeat" else []
    baseline_score = score(
        baseline_pool, references, origins,
        reference_ambiguous_intervals=ambiguous,
    )
    candidate_score = score(
        candidate_pool, references, origins,
        reference_ambiguous_intervals=ambiguous,
    )
    baseline_audit = audit(reads, origins, baseline, tuple(map(len, references)))
    candidate_audit = audit(normalized, origins, candidate, tuple(map(len, references)))
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "evidence": (
            "oracle_placements_and_strain_membership_not_deployable"
            if mode == "oracle" else "truth_blind_" + mode
        ),
        "placement_counts": placement_counts,
        "reads": len(reads),
        "changed_read_bases": sum(
            a != b for before, after in zip(reads, normalized)
            for a, b in zip(before.sequence, after.sequence)
        ),
        "raw_truth_disagreements_before": errors(reads),
        "raw_truth_disagreements_after": errors(normalized),
        "site_statuses": statuses,
        "unitig_n50_before": _n50([len(item.sequence) for item in baseline.unitigs]),
        "unitig_n50_after": _n50([len(item.sequence) for item in candidate.unitigs]),
        "unitigs_before": len(baseline.unitigs),
        "unitigs_after": len(candidate.unitigs),
        "resolved_unique_reference_bases_before": baseline_score["resolved_unique_reference_bases"],
        "resolved_unique_reference_bases_after": candidate_score["resolved_unique_reference_bases"],
        "discordant_reference_bases_before": baseline_score[
            "nonduplicated_accuracy_discordant_reference_bases"
        ],
        "discordant_reference_bases_after": candidate_score[
            "nonduplicated_accuracy_discordant_reference_bases"
        ],
        "diagnostic_mosaic_contigs_before": baseline_score["diagnostic_mosaic_contigs"],
        "diagnostic_mosaic_contigs_after": candidate_score["diagnostic_mosaic_contigs"],
        "origin_inconsistent_edges_before": baseline_audit["origin_inconsistent_edges"],
        "origin_inconsistent_edges_after": candidate_audit["origin_inconsistent_edges"],
    }


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 199001
    mode = sys.argv[2] if len(sys.argv) > 2 else "oracle"
    for panel, coverage in (("unique", 2), ("unique", 20), ("strains", 20)):
        print(json.dumps(run(seed, panel, coverage, mode=mode), sort_keys=True))
