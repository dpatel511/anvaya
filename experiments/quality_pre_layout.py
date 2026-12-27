"""Isolated, single-pass ordinary-error candidate; never modifies raw evidence.

Coordinates are physical raw 0-based positions. Provisional ungapped overlaps
discover observations only; they are not graph edges. Thresholds are frozen
development rules, not calibrated posterior guarantees or PCR independence.
"""

from collections import Counter, defaultdict
from dataclasses import replace
from math import exp, log

from anvaya.overlap_assembly import _candidate_alignments
from anvaya.overlap_index import _anchor_index
from anvaya.raw_consensus import BASES, observation_likelihoods
from anvaya.sequences import reverse_complement


SETTINGS = dict(target_max_q=15, donor_min_q=30, minimum_donors=3,
                minimum_posterior=.999, minimum_overlap=30,
                minimum_identity=.9, minimum_ry_identity=.9,
                anchor_k=15, anchors_per_read=8, occurrence_cap=100,
                minimum_anchor_matches=2, minimum_end_guard=5,
                guard_damage_rate=.1)


def _end_guard(rates):
    """Bases to withhold at one end: through the last one damaged at .1 or more."""
    return max([5, *(i for i, rate in enumerate(rates, start=1) if rate >= .1)])


def correct(reads, profile):
    """Return topology reads plus audit; all votes come from the input snapshot.

    Sequence-identical donors (including reverse complements) count once.
    Any reported alternative passing placement excludes that donor. The anchor
    sketch is not exhaustive and cannot certify repeat-origin uniqueness. High-Q
    disagreements outside the proposed site exclude the overlap. Terminal
    positions are withheld instead of treating damage as an ordinary error.
    """
    if any(r.qualities is None or len(r.qualities) != len(r.sequence) for r in reads):
        raise ValueError('complete raw FASTQ qualities required')
    if not reads:
        return [], dict(settings=SETTINGS, counts={}, changes=[])
    identities = [min(r.sequence, reverse_complement(r.sequence)) for r in reads]
    groups = {sequence: i for i, sequence in enumerate(sorted(set(identities)))}
    molecule_ids = [groups[sequence] for sequence in identities]
    group_members = defaultdict(set)
    for i, group in enumerate(molecule_ids):
        group_members[group].add(i)
    anchors = _anchor_index(reads, 15, 0, 8, 100)
    bits = max(1, max(len(r.sequence) for r in reads).bit_length())
    guard5 = _end_guard(profile.five_prime_ct)
    guard3 = _end_guard(profile.three_prime_ga)
    counts, changes, output = Counter(), [], []
    for index, target in enumerate(reads):
        sites = [p for p, q in enumerate(target.qualities)
                 if q <= 15 and guard5 <= p < len(target.sequence) - guard3
                 and target.sequence[p] in BASES]
        sequence = list(target.sequence)
        if not sites:
            output.append(target)
            continue
        counts['eligible_low_quality_sites'] += len(sites)
        trace = {}
        members = _candidate_alignments(target.sequence, reads, molecule_ids, anchors,
            group_members[molecule_ids[index]],
            anchor_k=15, anchors_per_read=8, maximum_anchor_occurrences=100,
            minimum_anchor_matches=2, minimum_overlap=30, minimum_identity=.9,
            minimum_ry_identity=.9, position_bits=bits, target_window=len(target.sequence),
            stage_trace=trace)
        passing = Counter(molecule_ids[i] for (i, _, _), stage in trace.items()
                          if stage in ('selected', 'molecule_selection_rejected'))
        observations = defaultdict(list)
        for member in members:
            if passing[molecule_ids[member.read_index]] != 1:
                counts['ambiguous_donors'] += 1
                continue
            donor = reads[member.read_index]
            start, stop = max(0, member.offset), min(len(sequence), member.offset + len(donor.sequence))
            def raw_position(p):
                oriented = p - member.offset
                return len(donor.sequence) - 1 - oriented if member.reverse else oriented
            if any(target.sequence[p] != member.sequence[p - member.offset]
                   and target.qualities[p] > 15 and donor.qualities[raw_position(p)] > 15
                   for p in range(start, stop)):
                counts['high_quality_conflicting_overlaps'] += 1
                continue
            for p in sites:
                if not start <= p < stop:
                    continue
                raw = raw_position(p)
                if donor.qualities[raw] >= 30 and guard5 <= raw < len(donor.sequence) - guard3:
                    observations[p].append((member, raw))
        for p in sites:
            donors = observations[p]
            alleles = {member.sequence[p - member.offset] for member, _ in donors}
            if len(alleles) > 1:
                counts['conflicting_sites'] += 1
                continue
            if len(donors) < 3 or not alleles or not alleles <= set(BASES):
                counts['insufficient_sites'] += 1
                continue
            after = next(iter(alleles))
            if after == target.sequence[p]:
                continue
            likelihoods = [observation_likelihoods(target.sequence[p], target.qualities[p],
                            p, len(sequence), False, profile)]
            likelihoods += [observation_likelihoods(reads[m.read_index].sequence[raw],
                reads[m.read_index].qualities[raw], raw, len(m.sequence), m.reverse, profile)
                for m, raw in donors]
            logs = [sum(log(max(row[b], 1e-300)) for row in likelihoods) for b in range(4)]
            weights = [exp(value - max(logs)) for value in logs]
            posterior = weights[BASES.index(after)] / sum(weights)
            if posterior < .999:
                counts['uncertain_sites'] += 1
                continue
            sequence[p] = after
            changes.append(dict(read_index=index, read=target.name, position_0based=p,
                before=target.sequence[p], after=after, posterior=posterior,
                donors=[m.read_index for m, _ in donors]))
        output.append(replace(target, sequence=''.join(sequence)))
    counts['changed_sites'] = len(changes)
    counts['changed_reads'] = len({change['read_index'] for change in changes})
    return output, dict(settings=SETTINGS, counts=dict(counts), changes=changes)
