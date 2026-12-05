"""Frozen 48-case development gate; truth is used only by evaluation.

Benefit: increased exact-origin continuity in at least one error scenario.
Safety: no lost correct coordinates, new wrong/discordant coordinates or extra
mosaics at either layout or raw-consensus stage versus either saved algorithm.
Failure stops production promotion; no threshold/seed replacement is permitted.
"""
import hashlib
import json
from pathlib import Path

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.sequences import reverse_complement
from controlled_assembly import score
from phase_first_validation import compact, compare
from quality_pre_layout import SETTINGS, correct
from variable_length_validation import fixture


def run(seed, panel, coverage, damage, error, *, include_joins=False, include_ordered=False, include_frontier=False, include_quality_overlap=False, include_normalization=False, include_ports=False):
    if (include_quality_overlap or include_normalization or include_ports) and damage:
        raise ValueError('quality-overlap validation is clean scope only')
    include_joins = include_joins or include_ordered or include_frontier or include_quality_overlap or include_normalization or include_ports
    refs, reads, origins, events, _ = fixture(seed, panel, damage, error, True, coverage)
    snapshot = tuple(reads)
    rates = tuple(damage * .65 ** i for i in range(5))
    profile = DamageProfile(rates, rates)
    corrected, audit = correct(reads, profile)
    assert tuple(reads) == snapshot
    corrections = dict(gains=0, losses=0, neither_matches_truth=0)
    for change in audit['changes']:
        ref, start, stop, reverse = origins[change['read_index']]
        physical = refs[ref][start:stop]
        if reverse:
            physical = reverse_complement(physical)
        truth = physical[change['position_0based']]
        category = ('gains' if change['after'] == truth else
                    'losses' if change['before'] == truth else 'neither_matches_truth')
        corrections[category] += 1
    full, outputs = {}, {}
    modes = ('production', 'raw_exact', 'quality_exact') + (('supported_joins',) if include_joins else ()) + (('ordered_extensions',) if include_ordered else ()) + (('joint_frontier',) if include_frontier else ()) + (('quality_overlap',) if include_quality_overlap else ()) + (('normalized_topology',) if include_normalization else ()) + (('port_preserving',) if include_ports else ())
    join_audit = ordered_audit = frontier_audit = overlap_audit = normalization_audit = ports_audit = None
    for mode in modes:
        if mode == 'production':
            pool, _ = assemble(reads, damage_profile=profile)
        else:
            if mode == 'port_preserving':
                from port_preserving_topology import normalize
                graph, ports_audit = normalize(reads)
                if include_quality_overlap:
                    assert ports_audit['proposal_audit'] == overlap_audit
            elif mode == 'normalized_topology':
                from evidence_topology_normalization import normalize
                graph, normalization_audit = normalize(reads)
                if include_quality_overlap:
                    assert normalization_audit['proposal_audit'] == overlap_audit
            elif mode == 'quality_overlap':
                from quality_overlap_graph import assemble as overlap_graph
                graph, overlap_audit = overlap_graph(reads)
            else:
                graph = assemble_exact_unitigs(reads if mode == 'raw_exact' else corrected)
            pool, placements = evidence_pool(reads, graph)
            assert placements['missing_raw_reads'] == 0
            assert tuple(r.raw for r in pool.records) == snapshot
            if mode == 'supported_joins':
                from supported_unitig_joins import join
                pool, join_audit = join(pool, profile)
                assert tuple(r.raw for r in pool.records) == snapshot
            elif mode == 'ordered_extensions':
                from ordered_unitig_extensions import extend
                pool, ordered_audit = extend(pool, profile)
                assert tuple(r.raw for r in pool.records) == snapshot
                assert {p.read_index for ps in pool.provenance_placements for p in ps} == set(range(len(reads)))
            elif mode == 'joint_frontier':
                from supported_unitig_joins import join
                from joint_frontier_consensus import extend
                pool, original_join_audit = join(pool, profile)
                assert original_join_audit == join_audit
                pool, frontier_audit = extend(pool, profile)
                assert tuple(r.raw for r in pool.records) == snapshot
                assert {p.read_index for ps in pool.provenance_placements for p in ps} == set(range(len(reads)))
        polished, _ = project_raw_consensus(pool, profile)
        outputs[mode] = {}
        for stage, sequences in (('layout', None), ('consensus', polished)):
            metrics = score(pool, refs, origins, sequences, damage_events=events,
                reference_ambiguous_intervals=[(0, 400, 700), (0, 1400, 1700)] if panel == 'repeat' else [],
                include_coordinate_states=True)
            full[mode, stage] = metrics
            outputs[mode][stage] = compact(metrics)
    candidate = 'port_preserving' if include_ports else 'normalized_topology' if include_normalization else 'quality_overlap' if include_quality_overlap else 'joint_frontier' if include_frontier else 'ordered_extensions' if include_ordered else 'supported_joins' if include_joins else 'quality_exact'
    baselines = ('production', 'raw_exact') + (('quality_exact',) if include_joins else ()) + (('supported_joins',) if include_ordered or include_frontier or include_quality_overlap or include_normalization or include_ports else ()) + (('quality_overlap',) if (include_normalization or include_ports) and include_quality_overlap else ()) + (('normalized_topology',) if include_ports and include_normalization else ())
    comparisons = {base: {stage: compare(full[base, stage], full[candidate, stage])
        for stage in ('layout', 'consensus')} for base in baselines}
    safe = all(not any(delta.values()) for stages in comparisons.values() for delta in stages.values())
    benefit_baseline = 'supported_joins' if include_ordered or include_frontier or include_quality_overlap or include_normalization or include_ports else 'quality_exact' if include_joins else 'raw_exact'
    benefit = outputs[candidate]['consensus']['longest_exact_origin_contig'] > outputs[benefit_baseline]['consensus']['longest_exact_origin_contig']
    result = dict(seed=seed, panel=panel, coverage=coverage, damage=damage, error=error,
                audit=audit, correction_truth=corrections, outputs=outputs, comparisons=comparisons,
                coordinate_safety_pass=safe, continuity_benefit=benefit, join_audit=join_audit)
    if include_ordered:
        result['ordered_audit'] = ordered_audit
        result['ordered_outputs_unchanged'] = all(full['supported_joins', stage] == full['ordered_extensions', stage]
                                                  for stage in ('layout', 'consensus'))
    if include_frontier:
        result['frontier_audit'] = frontier_audit
        result['frontier_outputs_unchanged'] = all(full['supported_joins', stage] == full['joint_frontier', stage]
                                                  for stage in ('layout', 'consensus'))
    if include_quality_overlap:
        result['overlap_audit'] = overlap_audit
    if include_normalization:
        result['normalization_audit'] = normalization_audit
    if include_ports:
        result['ports_audit'] = ports_audit
    return result


if __name__ == '__main__':
    paths = ['experiments/quality_pre_layout.py', 'experiments/quality_pre_layout_validation.py',
             'experiments/variable_length_validation.py', 'experiments/controlled_assembly.py',
             'src/anvaya/exact_string_graph.py', 'src/anvaya/damage_string_graph.py',
             'src/anvaya/raw_consensus.py', 'src/anvaya/overlap_assembly.py',
             'src/anvaya/overlap_index.py']
    print(json.dumps(dict(kind='manifest', settings=SETTINGS,
        evaluation_origin_policy='complete graph ancestry where supplied; consensus votes unchanged',
        seed_role='consumed_development', seeds=[199001, 199002], expected_cases=48,
        source_sha256={p: hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths})), flush=True)
    results = []
    for seed in (199001, 199002):
        for panel in ('unique', 'repeat', 'strains'):
            for depth in (2, 5, 10, 20):
                for damage, error in ((0, 0), (.25, .002)):
                    result = run(seed, panel, depth, damage, error)
                    results.append(result)
                    print(json.dumps(result), flush=True)
    print(json.dumps(dict(kind='gate', cases=len(results),
        safety_passed=sum(r['coordinate_safety_pass'] for r in results),
        benefit_cases=sum(r['continuity_benefit'] for r in results),
        promotion_gate_pass=all(r['coordinate_safety_pass'] for r in results)
                            and any(r['continuity_benefit'] for r in results))), flush=True)
