"""Research-only local super-reads from compatible raw molecule overlaps.

Offsets are 0-based relative to a seed read. Raw reads are never modified.
No reference sequence or simulated origin participates in construction.
"""

from collections import defaultdict
from dataclasses import dataclass
from math import exp, log

from anvaya.local_templates import _damage_explains
from anvaya.overlap_assembly import _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.raw_consensus import BASES, DamageProfile, observation_likelihoods
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


@dataclass(frozen=True, slots=True)
class SuperRead:
    sequence: str
    molecules: tuple[int, ...]


def _compatible(reads, left, right, profile, minimum_overlap):
    """Require a common overlap without an unexplained high-quality conflict."""
    left_index, left_offset, left_reverse = left
    right_index, right_offset, right_reverse = right
    a, b = reads[left_index], reads[right_index]
    a_sequence = reverse_complement(a.sequence) if left_reverse else a.sequence
    b_sequence = reverse_complement(b.sequence) if right_reverse else b.sequence
    start = max(left_offset, right_offset)
    stop = min(left_offset + len(a_sequence), right_offset + len(b_sequence))
    if stop - start < minimum_overlap:
        return False
    for position in range(start, stop):
        a_pos, b_pos = position - left_offset, position - right_offset
        a_base, b_base = a_sequence[a_pos], b_sequence[b_pos]
        if a_base == b_base:
            continue
        a_raw = len(a.sequence) - 1 - a_pos if left_reverse else a_pos
        b_raw = len(b.sequence) - 1 - b_pos if right_reverse else b_pos
        if a.qualities[a_raw] <= 10 or b.qualities[b_raw] <= 10:
            continue
        if (_damage_explains(a.sequence[a_raw], b_base, a_raw,
                             len(a.sequence), left_reverse, profile)
                or _damage_explains(b.sequence[b_raw], a_base, b_raw,
                                    len(b.sequence), right_reverse, profile)):
            continue
        return False
    return True


def _consensus(reads, placements, molecules, profile):
    columns = defaultdict(dict)
    for index, offset, reverse in placements:
        read = reads[index]
        for raw_position, raw_base in enumerate(read.sequence):
            if raw_base not in BASES:
                continue
            position = offset + (len(read.sequence) - 1 - raw_position
                                 if reverse else raw_position)
            molecule = molecules[index]
            observation = (index, raw_position, reverse)
            previous = columns[position].get(molecule)
            columns[position][molecule] = observation if previous is None else False
    calls = {}
    for position, by_molecule in columns.items():
        observations = [item for item in by_molecule.values() if item]
        if len(observations) < 2:
            continue
        scores = [0.0] * 4
        for index, raw_position, reverse in observations:
            read = reads[index]
            for base_index, likelihood in enumerate(observation_likelihoods(
                read.sequence[raw_position], read.qualities[raw_position],
                raw_position, len(read.sequence), reverse, profile,
            )):
                scores[base_index] += log(likelihood)
        best = max(range(4), key=scores.__getitem__)
        posterior = 1 / sum(exp(value - scores[best]) for value in scores)
        if posterior < .99:
            continue
        base = BASES[best]
        alternate = defaultdict(set)
        for index, raw_position, reverse in observations:
            read = reads[index]
            observed = read.sequence[raw_position]
            oriented = reverse_complement(observed) if reverse else observed
            if oriented != base and read.qualities[raw_position] >= 20:
                if not _damage_explains(observed, base, raw_position,
                                        len(read.sequence), reverse, profile):
                    alternate[oriented].add(molecules[index])
        if any(len(support) >= 2 for support in alternate.values()):
            continue
        calls[position] = base
    runs = []
    for position in sorted(calls):
        if not runs or position != runs[-1][-1] + 1:
            runs.append([])
        runs[-1].append(position)
    return tuple(("".join(calls[position] for position in run),
                  frozenset(molecule for position in run
                            for molecule, item in columns[position].items() if item))
                 for run in runs if len(run) >= 30)


def _local_groups(reads, profile, molecules):
    """Yield the original candidate groups with 0-based seed-relative offsets."""
    anchor_k, anchors_per_read, cap, minimum_overlap = 15, 8, 100, 30
    anchors = _anchor_index(reads, anchor_k, 0, anchors_per_read, cap)
    maximum_length = max(len(read.sequence) for read in reads)
    by_molecule = defaultdict(set)
    for index, molecule in enumerate(molecules):
        by_molecule[molecule].add(index)
    for seed_index, seed in enumerate(reads):
        candidates = _candidate_alignments(
            seed.sequence, reads, molecules, anchors,
            by_molecule[molecules[seed_index]], anchor_k=anchor_k,
            anchors_per_read=anchors_per_read,
            maximum_anchor_occurrences=cap, minimum_anchor_matches=1,
            minimum_overlap=minimum_overlap, minimum_identity=.9,
            minimum_ry_identity=.99, position_bits=maximum_length.bit_length(),
            target_window=maximum_length, low_quality_ry_rescue=True,
        )
        seed_placement = (seed_index, 0, False)
        selected = [seed_placement]
        for item in sorted(candidates, key=lambda item: (-item.support, item.read_index)):
            placement = (item.read_index, item.offset, item.reverse)
            if all(_compatible(reads, placement, member, profile,
                               minimum_overlap) for member in selected):
                selected.append(placement)
        if len(selected) < 2:
            continue
        yield tuple(selected)


def local_superreads(reads: list[Read], profile: DamageProfile,
                     molecule_ids: list[int] | None = None):
    """Emit supported local sequences and their immutable raw-molecule IDs."""
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")
    if any(read.qualities is None for read in reads):
        raise ValueError("local super-reads require FASTQ qualities")
    if not reads:
        return (), {"groups": 0, "unique_sequences": 0}
    supported = defaultdict(set)
    groups = 0
    for selected in _local_groups(reads, profile, molecules):
        groups += 1
        for sequence, provenance in _consensus(reads, selected, molecules, profile):
            supported[sequence].update(provenance)
    result = tuple(SuperRead(sequence, tuple(sorted(supported[sequence])))
                   for sequence in sorted(supported))
    return result, {"groups": groups, "unique_sequences": len(result),
                    "represented_molecules": len(set().union(*(set(item.molecules)
                                                                  for item in result)))}
