"""Research-only truth-blind local correction from read overlap neighborhoods.

Every offset is 0-based relative to one raw seed read; no reference or
simulator origin enters candidate discovery. Raw reads remain unchanged.
"""

from collections import defaultdict

from anvaya.local_templates import _damage_explains, local_template_candidate
from anvaya.overlap_assembly import _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.raw_consensus import DamageProfile, RawPlacement
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def _plausible(seed: Read, member: Read, offset: int, reverse: bool,
               profile: DamageProfile) -> bool:
    oriented = reverse_complement(member.sequence) if reverse else member.sequence
    for seed_position in range(max(0, offset),
                               min(len(seed.sequence), offset + len(oriented))):
        member_position = seed_position - offset
        if seed.sequence[seed_position] == oriented[member_position]:
            continue
        raw_position = (len(member.sequence) - 1 - member_position
                        if reverse else member_position)
        if (seed.qualities[seed_position] <= 10
                or member.qualities[raw_position] <= 10):
            continue
        if _damage_explains(
            seed.sequence[seed_position], oriented[member_position],
            seed_position, len(seed.sequence), False, profile,
        ) or _damage_explains(
            member.sequence[raw_position], seed.sequence[seed_position],
            raw_position, len(member.sequence), reverse, profile,
        ):
            continue
        return False
    return True


def normalize_from_overlap_neighborhoods(
    reads: list[Read], profile: DamageProfile,
    molecule_ids: list[int] | None = None,
    *, minimum_overlap: int = 30,
):
    """Normalize a seed only from unique per-molecule plausible overlaps.

    Candidate discovery uses the assembler's existing sketch index. This is
    an experiment, not a complete overlap oracle or a production route.
    """
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")
    if any(read.qualities is None for read in reads):
        raise ValueError("overlap template inference requires FASTQ qualities")
    if not reads:
        return [], {"neighborhoods": 0, "changed_bases": 0}
    anchor_k, anchors_per_read, cap = 15, 8, 100
    anchors = _anchor_index(reads, anchor_k, 0, anchors_per_read, cap)
    maximum_length = max(len(read.sequence) for read in reads)
    by_molecule = defaultdict(set)
    for index, molecule in enumerate(molecules):
        by_molecule[molecule].add(index)
    normalized = []
    neighborhoods = 0
    for seed_index, seed in enumerate(reads):
        candidates = _candidate_alignments(
            seed.sequence, reads, molecules, anchors,
            by_molecule[molecules[seed_index]],
            anchor_k=anchor_k, anchors_per_read=anchors_per_read,
            maximum_anchor_occurrences=cap, minimum_anchor_matches=1,
            minimum_overlap=minimum_overlap, minimum_identity=.9,
            minimum_ry_identity=.99,
            position_bits=maximum_length.bit_length(),
            target_window=maximum_length, low_quality_ry_rescue=True,
        )
        candidates = [candidate for candidate in candidates if _plausible(
            seed, reads[candidate.read_index], candidate.offset,
            candidate.reverse, profile,
        )]
        if not candidates:
            normalized.append(seed)
            continue
        neighborhoods += 1
        local_reads = [seed] + [reads[item.read_index] for item in candidates]
        placements = (RawPlacement(0, 0, False, 0, len(seed.sequence)),) + tuple(
            RawPlacement(index, item.offset, item.reverse, 0,
                         len(reads[item.read_index].sequence))
            for index, item in enumerate(candidates, start=1)
        )
        local_molecules = [molecules[seed_index]] + [
            molecules[item.read_index] for item in candidates
        ]
        _, corrected = local_template_candidate(
            local_reads, placements, profile, local_molecules,
        )
        normalized.append(corrected[0])
    changed = sum(a != b for before, after in zip(reads, normalized)
                  for a, b in zip(before.sequence, after.sequence))
    return normalized, {"neighborhoods": neighborhoods, "changed_bases": changed}
