"""Synthetic-only audit of indexed overlap pair decisions.

Read origins are 0-based, half-open and used only after truth-blind discovery
and scoring. Directed pairs are correlated; counts are not replicates.
"""

import json
from collections import Counter, defaultdict

from anvaya.overlap_assembly import _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.raw_consensus import DamageProfile

from haplotype_pair_likelihood import score_pair
from local_haplotype_superreads import _compatible
from variable_length_validation import fixture


def run(seed, panel, coverage):
    references, reads, origins = fixture(seed, panel, .25, .002,
                                         coverage=coverage)
    rates = tuple(.25 * .65 ** position for position in range(5))
    profile = DamageProfile(rates, rates)
    molecules = list(range(len(reads)))
    anchors = _anchor_index(reads, 15, 0, 8, 100)
    maximum = max(len(read.sequence) for read in reads)
    counts = Counter()
    score_ranges = defaultdict(list)
    for seed_index, seed_read in enumerate(reads):
        candidates = _candidate_alignments(
            seed_read.sequence, reads, molecules, anchors, {seed_index},
            anchor_k=15, anchors_per_read=8,
            maximum_anchor_occurrences=100, minimum_anchor_matches=1,
            minimum_overlap=30, minimum_identity=.9,
            minimum_ry_identity=.99, position_bits=maximum.bit_length(),
            target_window=maximum, low_quality_ry_rescue=True,
        )
        seed_origin = origins[seed_index]
        for item in candidates:
            member_origin = origins[item.read_index]
            expected_reverse = seed_origin[3] != member_origin[3]
            expected_offset = (
                member_origin[1] - seed_origin[1] if not seed_origin[3]
                else seed_origin[2] - member_origin[2]
            )
            if item.reverse != expected_reverse or item.offset != expected_offset:
                category = "false_geometry"
            elif panel == "unique" or seed_origin[0] == member_origin[0]:
                category = "same_strain"
            else:
                start = max(seed_origin[1], member_origin[1])
                stop = min(seed_origin[2], member_origin[2])
                informative = any(references[0][position] != references[1][position]
                                  for position in range(start, stop))
                category = ("different_strain_informative" if informative
                            else "different_strain_uninformative")
            evidence = score_pair(seed_read, reads[item.read_index], item.offset,
                                  item.reverse, profile)
            previous = _compatible(
                reads, (seed_index, 0, False),
                (item.read_index, item.offset, item.reverse), profile, 30,
            )
            counts[category] += 1
            counts[f"{category}_{evidence.decision}"] += 1
            counts[f"{category}_old_compatible"] += previous
            counts[f"{category}_old_compatible_new_different"] += (
                previous and evidence.decision == "different"
            )
            score_ranges[category].append(evidence.log_different_over_same)
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "reads": len(reads), "directed_candidates": sum(
            counts[key] for key in ("false_geometry", "same_strain",
                                    "different_strain_informative",
                                    "different_strain_uninformative")
        ),
        "counts": dict(sorted(counts.items())),
        "score_ranges": {
            category: {"min": min(values),
                       "median": sorted(values)[len(values) // 2],
                       "max": max(values)}
            for category, values in sorted(score_ranges.items())
        },
    }


if __name__ == "__main__":
    for seed in (417001, 417002):
        for panel, coverage in (("unique", 2), ("unique", 20),
                                ("strains", 20)):
            print(json.dumps(run(seed, panel, coverage), sort_keys=True),
                  flush=True)
