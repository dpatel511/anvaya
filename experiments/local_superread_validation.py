"""Synthetic-only opportunity check for local haplotype super-reads.

Simulation origins are 0-based, half-open and unavailable to the candidate.
This reports super-read and graph proxies, not a promotable primary assembly.
"""

import json
from collections import defaultdict

from anvaya.exact_string_graph import assemble_exact_unitigs
from anvaya.overlap_assembly import _n50
from anvaya.raw_consensus import DamageProfile
from anvaya.reads import Read
from anvaya.sequences import reverse_complement

from local_haplotype_superreads import local_superreads
from variable_length_validation import fixture


def _best_match(sequence, references, index):
    best = (len(sequence) + 1, -1, -1, False)
    for reverse, oriented in ((False, sequence),
                              (True, reverse_complement(sequence))):
        candidates = set()
        for offset in range(len(oriented) - 14):
            for reference_index, position in index.get(oriented[offset:offset + 15], ()):
                start = position - offset
                if 0 <= start <= len(references[reference_index]) - len(sequence):
                    candidates.add((reference_index, start))
        if not candidates:
            candidates = {(reference_index, start)
                          for reference_index, reference in enumerate(references)
                          for start in range(len(reference) - len(sequence) + 1)}
        for reference_index, start in candidates:
            reference = references[reference_index]
            differences = sum(a != b for a, b in zip(
                oriented, reference[start:start + len(sequence)]
            ))
            if differences < best[0]:
                best = differences, reference_index, start, reverse
                if differences == 0:
                    return best
    return best


def _mixed_strain_markers(sequence, match, references):
    if len(references) != 2 or match[1] < 0:
        return False
    _, _, start, reverse = match
    oriented = reverse_complement(sequence) if reverse else sequence
    observed = [0, 0]
    for offset, base in enumerate(oriented):
        alleles = references[0][start + offset], references[1][start + offset]
        if alleles[0] != alleles[1]:
            for index in (0, 1):
                observed[index] += base == alleles[index]
    return all(observed)


def run(seed, panel, coverage):
    references, reads, origins = fixture(seed, panel, .25, .002, coverage=coverage)
    rates = tuple(.25 * .65 ** position for position in range(5))
    profile = DamageProfile(rates, rates)
    superreads, diagnostics = local_superreads(reads, profile)
    baseline = assemble_exact_unitigs(reads)
    derived = [Read(f"superread_{index}", item.sequence)
               for index, item in enumerate(superreads)]
    combined = assemble_exact_unitigs(reads + derived) if derived else baseline
    derived_graph = assemble_exact_unitigs(derived) if derived else None
    index = defaultdict(list)
    for reference_index, reference in enumerate(references):
        for position in range(len(reference) - 14):
            index[reference[position:position + 15]].append((reference_index, position))
    matches = [_best_match(item.sequence, references, index) for item in superreads]
    derived_paths = derived_graph.unitigs if derived_graph else ()
    derived_matches = [_best_match(item.sequence, references, index)
                       for item in derived_paths]
    represented = set().union(*(set(item.molecules) for item in superreads))
    return {
        "seed": seed, "panel": panel, "coverage": coverage,
        "reads": len(reads), "superreads": len(superreads),
        "diagnostics": diagnostics,
        "unrepresented_raw_molecules": len(reads) - len(represented),
        "superread_exact_reference": sum(item[0] == 0 for item in matches),
        "superread_mismatches": sum(item[0] for item in matches),
        "superread_max_mismatches": max((item[0] for item in matches), default=0),
        "mixed_marker_superreads": sum(_mixed_strain_markers(
            item.sequence, match, references
        ) for item, match in zip(superreads, matches)),
        "mixed_marker_and_origin_superreads": sum(
            _mixed_strain_markers(item.sequence, match, references)
            and len({origins[molecule][0] for molecule in item.molecules}) > 1
            for item, match in zip(superreads, matches)
        ),
        "represented_minority_molecules": sum(
            origins[molecule][0] == 1 for molecule in represented
        ),
        "input_minority_molecules": sum(origin[0] == 1 for origin in origins),
        "derived_unitigs": len(derived_paths),
        "derived_mixed_marker_unitigs": sum(_mixed_strain_markers(
            item.sequence, match, references
        ) for item, match in zip(derived_paths, derived_matches)),
        "derived_unitig_max_mismatches": max(
            (item[0] for item in derived_matches), default=0
        ),
        "raw_graph_n50": _n50([len(item.sequence) for item in baseline.unitigs]),
        "derived_only_graph_n50": (
            _n50([len(item.sequence) for item in derived_graph.unitigs])
            if derived_graph else 0
        ),
        "raw_plus_derived_graph_n50": _n50(
            [len(item.sequence) for item in combined.unitigs]
        ),
    }


if __name__ == "__main__":
    for seed in (199001, 199002):
        for panel, coverage in (("unique", 2), ("unique", 20),
                                ("strains", 20)):
            print(json.dumps(run(seed, panel, coverage), sort_keys=True),
                  flush=True)
