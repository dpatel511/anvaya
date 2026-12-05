"""Synthetic-only opportunity check for linked local super-read groups.

Read origins are 0-based, half-open and used only for evaluation. The phase
evidence and all candidate sequences use raw reads, not reference coordinates.
"""

import json
from collections import Counter, defaultdict

from anvaya.overlap_progressive import ProgressiveSequencePool
from anvaya.phase_blocks import phase_placements
from anvaya.raw_consensus import DamageProfile, RawPlacement

from local_haplotype_superreads import _consensus, _local_groups
from local_superread_validation import _best_match, _mixed_strain_markers
from variable_length_validation import fixture


def _group_phase(pool, placements, profile):
    left = min(offset for _, offset, _ in placements)
    aligned = tuple(RawPlacement(index, offset - left, reverse, 0,
                                 len(pool.records[index].raw.sequence))
                    for index, offset, reverse in placements)
    length = max(item.offset + len(pool.records[item.read_index].raw.sequence)
                 for item in aligned)
    return phase_placements(pool, length, aligned, profile).phase


def run(seed, panel, coverage):
    references, reads, origins = fixture(seed, panel, .25, .002,
                                         coverage=coverage)
    rates = tuple(.25 * .65 ** position for position in range(5))
    profile = DamageProfile(rates, rates)
    molecules = list(range(len(reads)))
    pool = ProgressiveSequencePool.from_reads(reads, molecules)
    index = defaultdict(list)
    for reference_index, reference in enumerate(references):
        for position in range(len(reference) - 14):
            index[reference[position:position + 15]].append((reference_index, position))
    counts = Counter()
    linked_members = set()
    supported = defaultdict(set)
    for placements in _local_groups(reads, profile, molecules):
        counts["groups"] += 1
        phase = _group_phase(pool, placements, profile)
        counts["groups_with_variable_sites"] += bool(phase.variable_positions_0based)
        counts["groups_with_links"] += bool(phase.links)
        counts["links"] += len(phase.links)
        original = _consensus(reads, placements, molecules, profile)
        mixed = any(_mixed_strain_markers(sequence,
                        _best_match(sequence, references, index), references)
                    for sequence, _ in original)
        counts["groups_with_mixed_marker_sequence"] += mixed
        counts["mixed_groups_with_links"] += mixed and bool(phase.links)
        counts["mixed_groups_without_links"] += mixed and not phase.links
        for link in phase.links:
            for _, _, supporting in link.allele_pair_molecules:
                linked_members.update(supporting)
                selected = tuple(item for item in placements
                                 if molecules[item[0]] in supporting)
                for sequence, provenance in _consensus(
                    reads, selected, molecules, profile,
                ):
                    supported[sequence].update(provenance)
    mixed_outputs = 0
    for sequence in supported:
        match = _best_match(sequence, references, index)
        mixed_outputs += _mixed_strain_markers(sequence, match, references)
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "reads": len(reads), "counts": dict(sorted(counts.items())),
        "linked_source_molecules": len(linked_members),
        "linked_minority_molecules": sum(origins[index][0] == 1
                                         for index in linked_members),
        "input_minority_molecules": sum(origin[0] == 1 for origin in origins),
        "linked_only_superreads": len(supported),
        "linked_only_mixed_marker_superreads": mixed_outputs,
    }


if __name__ == "__main__":
    for seed in (417003, 417004):
        for panel, coverage in (("unique", 2), ("unique", 20),
                                ("strains", 20)):
            print(json.dumps(run(seed, panel, coverage), sort_keys=True),
                  flush=True)
