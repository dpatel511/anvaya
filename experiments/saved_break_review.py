"""Bounded stopped-end review of saved assemblies; no FASTQ or assembler calls.

Offsets/intervals are 0-based/half-open. Private pilot metadata reconstructs
selected raw observations for evaluation only. Candidate discovery and sampling
never use origins. Shared-prefix support is an opportunity, not a join proof.
"""
import csv
import gzip
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from math import exp, log
from pathlib import Path

from anvaya.damage_string_graph import _damage_compatible_edge
from anvaya.overlap_assembly import _Alignment, _CandidateDiagnostics, _candidate_alignments, _target_anchors
from anvaya.raw_consensus import DamageProfile, observation_likelihoods
from anvaya.reads import Read, load_reads
from anvaya.sequences import reverse_complement

ROOT = Path(__file__).resolve().parents[1]
SALT = 'break-review-20261012-v1'
SAMPLE_SIZE = 64
PASSING = {'selected', 'molecule_selection_rejected'}


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def saved_fasta(path):
    return [Read(r.name.split()[0], r.sequence) for r in load_reads(path)]


def sample_ends(condition, names, supported, count=SAMPLE_SIZE):
    samples, populations = [], {}
    for partition in ('supported', 'unresolved'):
        ends = [(name, side) for name in names if (name in supported) == (partition == 'supported')
                for side in ('left', 'right')]
        populations[partition] = len(ends)
        key = lambda end: hashlib.sha256(f'{SALT}|{condition}|{end[0]}|{end[1]}'.encode()).hexdigest()
        samples.extend((partition, *end) for end in sorted(ends, key=key)[:count])
    return samples, populations


def index_sequences(reads, window):
    bits = max(len(r.sequence) for r in reads).bit_length()
    anchors = defaultdict(list)
    for i, read in enumerate(reads):
        for anchor, position, reverse in _target_anchors(read.sequence, 15, 8, window):
            if len(anchors[anchor]) <= 100:
                anchors[anchor].append((i << (bits+1)) | (position << 1) | reverse)
    return anchors, bits


def query_end(reads, source, flip, anchors, bits, window):
    sequence = reverse_complement(reads[source].sequence) if flip else reads[source].sequence
    trace, diagnostics = {}, _CandidateDiagnostics()
    _candidate_alignments(sequence, reads, list(range(len(reads))), anchors, {source},
        anchor_k=15, anchors_per_read=8, maximum_anchor_occurrences=100,
        minimum_anchor_matches=1, minimum_overlap=30, minimum_identity=.9,
        minimum_ry_identity=.99, position_bits=bits, target_window=window,
        diagnostics=diagnostics, stage_trace=trace)
    proper = []
    for (target, reverse, offset), stage in sorted(trace.items()):
        if stage in PASSING and 0 < offset < len(sequence) and offset+len(reads[target].sequence) > len(sequence):
            proper.append((target, reverse, offset))
    return sequence, proper, trace, asdict(diagnostics)


def proposal_votes(poses, sequences, eligible):
    """Union original placements once; inconsistent offsets/orientations abstain."""
    proposals = defaultdict(set)
    for node, flip, shift in poses:
        length = len(sequences[node])
        for raw_index, offset, reverse, raw_length in eligible[node]:
            local = length-offset-raw_length if flip else offset
            proposals[raw_index].add((shift+local, reverse != flip))
    return {i: next(iter(ps)) for i, ps in proposals.items() if len(ps) == 1}, sum(len(ps) > 1 for ps in proposals.values())


def shared_prefix(flanks):
    if not flanks:
        return ''
    length = next((p for p, bases in enumerate(zip(*flanks)) if len(set(bases)) != 1),
                  min(map(len, flanks)))
    return flanks[0][:length]


def prefix_evidence(prefix, offset, votes, raw, profile):
    """Fixed single-allele likelihood; independent raw IDs, Q20, three strings.

    Conditional on supplied placements. Does not certify their context or linkage.
    """
    supported, stop_reason, minimum_posterior = 0, 'prefix_exhausted', 1.0
    for position, base in enumerate(prefix, offset):
        observations = []
        for i, (shift, reverse) in votes.items():
            read = raw[i]
            p = position-shift
            if not 0 <= p < len(read.sequence):
                continue
            p = len(read.sequence)-1-p if reverse else p
            if read.qualities[p] >= 20:
                observations.append((i, p, reverse))
        identities = {min(raw[i].sequence, reverse_complement(raw[i].sequence)) for i, _, _ in observations}
        if len(observations) < 3 or len(identities) < 3:
            stop_reason = 'insufficient_independent_raw_support'
            break
        values = [0.0]*4
        for i, p, reverse in observations:
            read = raw[i]
            likelihoods = observation_likelihoods(read.sequence[p], read.qualities[p], p,
                                                  len(read.sequence), reverse, profile)
            for j, value in enumerate(likelihoods):
                values[j] += log(max(value, 1e-300))
        maximum = max(values)
        posterior = exp(values['ACGT'.index(base)]-maximum)/sum(exp(v-maximum) for v in values)
        minimum_posterior = min(minimum_posterior, posterior)
        if posterior < .99:
            stop_reason = 'prefix_posterior_rejected'
            break
        supported += 1
    return dict(raw_supported_prefix_bases=supported, stop_reason=stop_reason,
                minimum_tested_posterior=minimum_posterior)


def overlap_gate(sequence, target_sequence, offset, votes, raw, profile):
    alignments = [_Alignment(i, reverse_complement(raw[i].sequence) if rev else raw[i].sequence, shift, 0, rev)
                  for i, (shift, rev) in votes.items()]
    corrections, reason = _damage_compatible_edge(raw, {i: i for i in raw}, sequence,
        target_sequence, offset, profile, alignments, profile_posterior_gate=True)
    for p, _ in corrections:
        covered = []
        for alignment in alignments:
            q = p-alignment.offset
            if 0 <= q < len(alignment.sequence):
                q = len(alignment.sequence)-1-q if alignment.reverse else q
                if raw[alignment.read_index].qualities[q] >= 20:
                    covered.append(raw[alignment.read_index].sequence)
        if len({min(s, reverse_complement(s)) for s in covered}) < 3:
            return (), 'duplicate_sequence_support'
    return corrections, reason


def origin_transform(length, placements, origins, reference_length):
    transforms = set()
    for i, offset, flip, raw_length in placements:
        start, stop, raw_reverse = origins[i]
        if stop-start != raw_length or not 0 <= offset <= length-raw_length:
            raise ValueError('saved placement bounds/length mismatch')
        reverse = raw_reverse != flip
        transforms.add((reverse, (reference_length-stop if reverse else start)-offset))
    if len(transforms) != 1:
        return None
    reverse, start = next(iter(transforms))
    if not 0 <= start <= reference_length-length:
        return None
    return reverse, start


def expected_continuations(source, flip, sequences, transforms, reference_length):
    """Restricted unique-ancestry coordinate proxy, never candidate discovery."""
    transform = transforms[source]
    if transform is None:
        return None
    reverse, start = transform
    if flip:
        reverse, start = not reverse, reference_length-start-len(sequences[source])
    expected = []
    for target, placement in enumerate(transforms):
        if target == source or placement is None:
            continue
        target_reverse, position = placement
        target_flip = reverse != target_reverse
        if target_flip:
            position = reference_length-position-len(sequences[target])
        shift = position-start
        if 0 < shift <= len(sequences[source])-30 and shift+len(sequences[target]) > len(sequences[source]):
            expected.append((target, target_flip, shift))
    return expected


def reconstruct(ids, origins, reference, events_path, condition):
    """Recover the generator's saved observations, not infer/correct reads."""
    sequences, qualities = {}, {}
    for i in ids:
        start, stop, reverse = origins[i]
        sequence = reference[start:stop]
        sequences[i] = list(reverse_complement(sequence) if reverse else sequence)
        qualities[i] = [35]*len(sequence)
    with gzip.open(events_path, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            i = int(row['read'].removeprefix('molecule_'))
            if i in ids:
                p = int(row['raw_position_0based'])
                if sequences[i][p] != row['source_base']:
                    raise ValueError('event source does not match saved origin')
                sequences[i][p] = row['clean_base' if condition == 'clean' else 'damaged_base']
                qualities[i][p] = 10 if int(row['sequencing_error']) else 35
    return {i: Read(f'molecule_{i}', ''.join(s), tuple(qualities[i])) for i, s in sequences.items()}


def inspect(condition, origins, reference, pilot):
    base = ROOT/f'results/bsub168-5x-supported-joins-{condition}-v1'
    directory = base/'supported_joins'
    manifest = json.loads((base/'manifest.json').read_text())
    recorded = manifest['source_input_tool_sha256']
    frozen_files = [ROOT/'src/anvaya/overlap_assembly.py', ROOT/'src/anvaya/damage_string_graph.py',
                    ROOT/'src/anvaya/raw_consensus.py', ROOT/'data/single-species/NC_000964.3.fasta',
                    *sorted((pilot/condition).glob('*.prof'))]
    for path in frozen_files:
        relative = str(path.relative_to(ROOT))
        expected = next(value for key, value in recorded.items() if key.endswith(relative))
        if sha(path) != expected:
            raise ValueError(f'frozen source/profile/reference changed: {relative}')
    reads = saved_fasta(directory/'before.fasta')  # Confirmed <=17 MB saved assemblies.
    sequences = [r.sequence for r in reads]
    names = [r.name for r in reads]
    lookup = {n: i for i, n in enumerate(names)}
    if len(lookup) != len(reads):
        raise ValueError('duplicate saved contig IDs')
    partitions = {}
    for partition, filename in (('supported', 'assembled.fasta'), ('unresolved', 'unresolved.fasta')):
        records = saved_fasta(directory/filename)
        partitions[partition] = {r.name for r in records}
        if len(partitions[partition]) != len(records) or any(sequences[lookup[r.name]] != r.sequence for r in records):
            raise ValueError('saved partition sequence/ID mismatch')
    if partitions['supported'] & partitions['unresolved'] or set(names) != set.union(*partitions.values()):
        raise ValueError('saved partitions omit or duplicate outputs')
    samples, populations = sample_ends(condition, names, partitions['supported'])
    transforms, membership, original_placements = [], Counter(), {}
    with (directory/'provenance.tsv').open() as handle:
        groups = itertools.groupby(csv.DictReader(handle, delimiter='\t'), lambda row: row['contig'])
        for read, (name, rows) in itertools.zip_longest(reads, groups):
            if read.name != name:
                raise ValueError('FASTA/provenance group join mismatch')
            placements = []
            for row in rows:
                i = int(row['raw_index'])
                start, stop, _ = origins[i]
                if row['read'] != f'molecule_{i}' or int(row['molecule']) != i or int(row['read_start_0based']) != 0 or int(row['read_stop_exclusive']) != stop-start:
                    raise ValueError('raw ID/interval mismatch')
                placed = (i, int(row['offset_0based']), bool(int(row['reverse'])), stop-start)
                placements.append(placed)
                original_placements[i] = (lookup[name], *placed)
                membership[i] += 1
            if not placements:
                raise ValueError('output has no ancestry')
            transforms.append(origin_transform(len(read.sequence), placements, origins, len(reference)))
    if set(membership) != set(range(len(origins))):
        raise ValueError('missing raw ancestry')
    eligible = defaultdict(list)
    with (directory/'placements.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            i = int(row['read_index'])
            node = lookup[row['contig_id']]
            raw_length = origins[i][1]-origins[i][0]
            if membership[i] != 1 or row['status'] != 'eligible' or row['read_name'] != f'molecule_{i}' or int(row['molecule_id']) != i:
                raise ValueError('saved voting placement is not globally unique')
            if int(row['read_start_0based']) != 0 or int(row['read_stop_exclusive']) != raw_length:
                raise ValueError('partial raw vote in this full-fragment pilot')
            placed = (i, int(row['full_read_offset']), row['strand'] == '-', raw_length)
            if (node, *placed) != original_placements[i]:
                raise ValueError('eligible placement differs from full ancestry')
            eligible[node].append(placed)
    if sum(map(len, eligible.values())) != sum(n == 1 for n in membership.values()):
        raise ValueError('unique ancestry/eligible vote counts disagree')
    window = max(stop-start for start, stop, _ in origins)
    anchors, bits = index_sequences(reads, window)
    cache = {}
    def search(node, flip):
        if (node, flip) not in cache:
            cache[node, flip] = query_end(reads, node, flip, anchors, bits, window)
        return cache[node, flip]
    pending, needed = [], set()
    for partition, name, side in samples:
        source, flip = lookup[name], side == 'left'
        sequence, candidates, trace, diagnostics = search(source, flip)
        poses = [(source, flip, 0), *candidates]
        votes, ambiguous = proposal_votes(poses, sequences, eligible)
        needed.update(votes)
        for target, reverse, offset in candidates:
            pair, _ = proposal_votes([(source, flip, 0), (target, reverse, offset)], sequences, eligible)
            needed.update(pair)
        expected = expected_continuations(source, flip, sequences, transforms, len(reference))
        stages = Counter(trace.get(pair, 'no_anchor_vote') for pair in expected or ())
        pending.append((partition, name, side, source, flip, sequence, candidates, diagnostics, votes, ambiguous, expected, stages))
    raw = reconstruct(needed, origins, reference, pilot/'events.tsv.gz', condition)
    profile = DamageProfile.from_prefix(pilot/condition/'profile')
    reverse_reference = reverse_complement(reference)
    results, counts = [], {p: Counter() for p in populations}
    for partition, name, side, source, flip, sequence, candidates, diagnostics, votes, ambiguous, expected, stages in pending:
        details, flanks = [], []
        for target, reverse, offset in candidates:
            target_sequence = reverse_complement(sequences[target]) if reverse else sequences[target]
            flanks.append(target_sequence[len(sequence)-offset:])
            pair, pair_ambiguous = proposal_votes([(source, flip, 0), (target, reverse, offset)], sequences, eligible)
            corrections, reason = overlap_gate(sequence, target_sequence, offset, pair, raw, profile)
            _, aggregate_reason = overlap_gate(sequence, target_sequence, offset, votes, raw, profile)
            _, incoming, _, reciprocal_diagnostics = search(target, not reverse)
            mirror_shift = len(target_sequence)-(len(sequence)-offset)
            reciprocal = (source, not flip, mirror_shift) in incoming
            details.append(dict(target=names[target], reverse=reverse, offset_0based=offset,
                overlap=len(sequence)-offset, extension=len(flanks[-1]), overlap_gate=reason,
                aggregate_overlap_gate=aggregate_reason,
                corrections=corrections, ambiguous_pair_raw=pair_ambiguous,
                target_incoming_candidates=len(incoming), reciprocal_seen=reciprocal,
                reciprocal_capped=bool(reciprocal_diagnostics['occurrence_capped_anchors']),
                expected_in_unique_origin_proxy=None if expected is None else (target, reverse, offset) in expected))
        prefix = shared_prefix(flanks)
        evidence = prefix_evidence(prefix, len(sequence), votes, raw, profile)
        category = ('no_indexed_dovetail' if not candidates else 'one_indexed_dovetail' if len(candidates) == 1
                    else 'competing_shared_prefix' if prefix else 'competing_first_base')
        counts[partition][category] += 1
        counts[partition]['sampled_ends'] += 1
        counts[partition]['origin_unresolved'] += expected is None
        counts[partition]['proxy_has_continuation'] += bool(expected)
        opportunity = len(candidates) > 1 and evidence['raw_supported_prefix_bases'] > 0
        counts[partition]['shared_prefix_raw_opportunity'] += opportunity
        if opportunity:
            counts[partition]['opportunity_prefix_bases'] += evidence['raw_supported_prefix_bases']
            counts[partition]['opportunity_all_pair_overlaps_pass'] += all(d['overlap_gate'] in ('exact', 'damage_compatible') for d in details)
            counts[partition]['opportunity_all_aggregate_overlaps_pass'] += all(d['aggregate_overlap_gate'] in ('exact', 'damage_compatible') for d in details)
        proxy_truth = None
        if transforms[source] is not None:
            reverse, start = transforms[source]
            if flip:
                reverse, start = not reverse, len(reference)-start-len(sequence)
            oriented = reverse_reference if reverse else reference
            n = evidence['raw_supported_prefix_bases']
            proxy_truth = dict(source_exact=sequence == oriented[start:start+len(sequence)],
                supported_prefix_exact=prefix[:n] == oriented[start+len(sequence):start+len(sequence)+n] if n else None,
                oriented_start_0based=start, reverse=reverse)
            if opportunity:
                counts[partition]['opportunity_proxy_correct_prefix'] += bool(proxy_truth['supported_prefix_exact'])
        results.append(dict(partition=partition, source=name, side=side, source_sequence=sequence,
            source_flip=flip, category=category, candidate_search=diagnostics, candidates=details,
            proxy_expected_stages=stages, proxy_expected_count=None if expected is None else len(expected),
            proxy_expected_pairs=None if expected is None else [(names[t], r, p) for t, r, p in expected],
            shared_prefix=prefix, ambiguous_aggregate_raw=ambiguous, **evidence,
            origin_proxy_truth=proxy_truth,
            raw_evaluation_observations=[dict(raw_index=i, sequence=raw[i].sequence, qualities=raw[i].qualities,
                offset_0based=p, reverse=r) for i, (p, r) in sorted(votes.items())]))
    summary = dict(strata={p: dict(population_ends=populations[p], **counts[p]) for p in populations},
        weighted_shared_prefix_opportunity_fraction=sum(populations[p]*counts[p]['shared_prefix_raw_opportunity']/counts[p]['sampled_ends']
            for p in populations)/sum(populations.values()), raw_reconstructed=len(raw),
        ancestry_raw_reads=len(membership), unique_raw_reads=sum(n == 1 for n in membership.values()),
        unresolved_origin_contigs=sum(t is None for t in transforms), indexed_queries=len(cache))
    files = [directory/n for n in ('before.fasta', 'consensus.fasta', 'assembled.fasta', 'unresolved.fasta',
                                   'provenance.tsv', 'placements.tsv')]+[base/'manifest.json']
    return dict(summary=summary, sampled_ends=results, sha256={str(p.relative_to(ROOT)): sha(p) for p in files})


def main():
    pilot = ROOT/'results/bsub168-5x-pilot-v1/input'
    references = load_reads(ROOT/'data/single-species/NC_000964.3.fasta')
    if len(references) != 1 or len(references[0].sequence) != 4215606:
        raise ValueError('require the frozen single-record pilot reference')
    reference = references[0].sequence
    origins = []
    with gzip.open(pilot/'origins.tsv.gz', 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['read'] != f'molecule_{len(origins)}':
                raise ValueError('origin IDs are not sequential')
            origins.append((int(row['start_0based']), int(row['stop_exclusive']), bool(int(row['reverse']))))
    generation = json.loads((pilot/'generation.json').read_text())
    if len(origins) != generation['reads']:
        raise ValueError('saved origin count differs from generator manifest')
    for path in (pilot/'origins.tsv.gz', pilot/'events.tsv.gz'):
        expected = next(value for key, value in generation['sha256'].items() if key.endswith(str(path.relative_to(ROOT))))
        if sha(path) != expected:
            raise ValueError('saved private evaluation metadata changed')
    output = dict(sampling=dict(salt=SALT, per_condition_partition=SAMPLE_SIZE),
        limitations=['one consumed simulated 5x pilot, not empirical or independent validation',
            'candidate tracing on saved post-join unitigs, not replay of the pre-join graph',
            'only sampled source and candidate reciprocal queries; not a global edge-selection replay',
            'unique ancestry coordinate proxy excludes repeat/mixed origins without proving wrong assembly',
            'raw observations reconstructed from private metadata for evaluation only',
            'prefix posterior assumes independent molecules and fixed placements; no context/linkage safety proof',
            'correlated contig ends; descriptive stratified fractions, no statistical confidence claims',
            'no predicted N50 gain from local prefix opportunities'], conditions={})
    for condition in ('clean', 'damaged'):
        output['conditions'][condition] = inspect(condition, origins, reference, pilot)
    files = [Path(__file__), ROOT/'src/anvaya/overlap_assembly.py', ROOT/'src/anvaya/damage_string_graph.py',
             ROOT/'src/anvaya/raw_consensus.py', pilot/'origins.tsv.gz', pilot/'events.tsv.gz', pilot/'generation.json',
             ROOT/'data/single-species/NC_000964.3.fasta', *pilot.glob('*/*.prof')]
    output['source_sha256'] = {str(p.relative_to(ROOT)): sha(p) for p in files}
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
