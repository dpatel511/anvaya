"""Research-only local template test on prevalidated, fixed read placements.

Offsets and read intervals are 0-based; intervals are half-open. This does not
discover placements, phase distant variants, or feed the production assembler.
"""

from collections import defaultdict
from dataclasses import dataclass
from math import exp, log

from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import BASES, DamageProfile, RawPlacement, observation_likelihoods
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


@dataclass(frozen=True, slots=True)
class LocalSite:
    position: int
    status: str
    alleles: tuple[str, ...]
    posterior: float
    molecules: int


def _damage_explains(raw_base: str, true_base: str, raw_position: int,
                     read_length: int, reverse: bool, profile: DamageProfile) -> bool:
    true_raw = reverse_complement(true_base) if reverse else true_base
    if true_raw == "C" and raw_base == "T":
        return (raw_position < len(profile.five_prime_ct)
                and profile.five_prime_ct[raw_position] > 0)
    if true_raw == "G" and raw_base == "A":
        distance = read_length - 1 - raw_position
        return (distance < len(profile.three_prime_ga)
                and profile.three_prime_ga[distance] > 0)
    return False


def local_template_candidate(reads: list[Read], placements: tuple[RawPlacement, ...],
                             profile: DamageProfile,
                             molecule_ids: list[int] | None = None):
    """Return conservative site calls and damage/error-normalized raw reads.

    The caller compares a single latent base with observed alternatives. Two
    independently supported alleles remain split; a singleton interior high-Q
    alternative stays uncertain. It is a local hypothesis test, not haplotype
    phasing. Placements must have been validated independently of these calls.
    """
    molecules = list(range(len(reads))) if molecule_ids is None else molecule_ids
    if len(molecules) != len(reads):
        raise ValueError("molecule IDs must align one-to-one with reads")
    if len({placement.read_index for placement in placements}) != len(placements):
        raise ValueError("each read requires one unambiguous local placement")
    columns = defaultdict(dict)
    for placement in placements:
        read = reads[placement.read_index]
        if not 0 <= placement.read_start <= placement.read_stop <= len(read.sequence):
            raise ValueError("invalid 0-based half-open read interval")
        if read.qualities is None or len(read.qualities) != len(read.sequence):
            raise ValueError("local template inference requires aligned FASTQ qualities")
        for raw_position in range(placement.read_start, placement.read_stop):
            position = placement.offset + (
                len(read.sequence) - 1 - raw_position if placement.reverse else raw_position
            )
            raw_base = read.sequence[raw_position]
            if raw_base not in BASES or read.qualities[raw_position] < 3:
                continue
            oriented_base = reverse_complement(raw_base) if placement.reverse else raw_base
            observation = (placement.read_index, raw_position, oriented_base,
                           placement.reverse)
            column = columns[position]
            molecule = molecules[placement.read_index]
            if molecule in column and column[molecule] != observation:
                column[molecule] = None
            else:
                column.setdefault(molecule, observation)

    calls = []
    corrections = defaultdict(dict)
    for position in sorted(columns):
        observations = [item for item in columns[position].values() if item is not None]
        if not observations:
            continue
        logs = [0.0] * 4
        for read_index, raw_position, _, reverse in observations:
            read = reads[read_index]
            likelihoods = observation_likelihoods(
                read.sequence[raw_position], read.qualities[raw_position], raw_position,
                len(read.sequence),
                reverse, profile,
            )
            for index, likelihood in enumerate(likelihoods):
                logs[index] += log(likelihood)
        best = max(range(4), key=lambda index: logs[index])
        posterior = 1 / sum(exp(value - logs[best]) for value in logs)
        base = BASES[best]
        alternate = defaultdict(list)
        for read_index, raw_position, observed, reverse in observations:
            if observed != base and reads[read_index].qualities[raw_position] >= 20:
                alternate[observed].append((read_index, raw_position, reverse))
        supported = tuple(sorted(allele for allele, evidence in alternate.items()
                                 if len(evidence) >= 2))
        if supported:
            status, alleles = "split", (base, *supported)
        elif any(
            not _damage_explains(
                reads[read_index].sequence[raw_position], base, raw_position,
                len(reads[read_index].sequence), reverse, profile,
            )
            for evidence in alternate.values()
            for read_index, raw_position, reverse in evidence
        ):
            status, alleles = "uncertain", ()
        elif len(observations) >= 3 and posterior >= .99 and sum(
            observed == base and reads[read_index].qualities[raw_position] >= 20
            for read_index, raw_position, observed, _ in observations
        ) >= 2:
            status, alleles = "called", (base,)
        else:
            status, alleles = "uncertain", ()
        calls.append(LocalSite(position, status, alleles, posterior, len(observations)))
        if status == "called":
            for read_index, raw_position, observed, reverse in observations:
                read = reads[read_index]
                if observed == base:
                    continue
                if (read.qualities[raw_position] <= 10 or _damage_explains(
                    read.sequence[raw_position], base, raw_position,
                    len(read.sequence), reverse, profile,
                )):
                    corrections[read_index][raw_position] = (
                        reverse_complement(base) if reverse else base
                    )

    normalized = []
    for index, read in enumerate(reads):
        sequence = list(read.sequence)
        for position, base in corrections[index].items():
            sequence[position] = base
        normalized.append(Read(read.name, "".join(sequence), read.qualities))
    return tuple(calls), normalized


def normalize_on_exact_unitigs(reads: list[Read], profile: DamageProfile,
                               molecule_ids: list[int] | None = None):
    """Research-only truth-blind placements from unambiguous exact unitigs."""
    graph = assemble_exact_unitigs(reads)
    pool, placement_counts = evidence_pool(reads, graph, molecule_ids)
    normalized = list(reads)
    statuses = defaultdict(int)
    for unitig in pool.derived:
        placements = unitig.raw_placements or ()
        if not placements:
            continue
        indices = [placement.read_index for placement in placements]
        local = [reads[index] for index in indices]
        local_placements = tuple(
            RawPlacement(local_index, placement.offset, placement.reverse,
                         placement.read_start, placement.read_stop)
            for local_index, placement in enumerate(placements)
        )
        local_molecules = (
            [molecule_ids[index] for index in indices] if molecule_ids is not None
            else indices
        )
        calls, corrected = local_template_candidate(
            local, local_placements, profile, local_molecules,
        )
        for index, read in zip(indices, corrected):
            normalized[index] = read
        for call in calls:
            statuses[call.status] += 1
    return normalized, {**placement_counts, "site_statuses": dict(statuses)}
