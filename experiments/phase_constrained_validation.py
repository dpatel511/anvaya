"""Frozen synthetic comparison of cumulative constraints on the same graph."""

from dataclasses import replace
import hashlib
import json
from pathlib import Path
from time import perf_counter

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from controlled_assembly import score
from phase_constrained_paths import extract
from phase_first_templates import normalize
from phase_first_validation import compact, compare
from variable_length_validation import fixture


def run(seed, panel, depth, damage, error):
    refs, reads, origins, events, _ = fixture(seed, panel, damage, error, True, depth)
    rates = tuple(damage * .65 ** i for i in range(5))
    profile = DamageProfile(rates, rates)
    start = perf_counter()
    production, _ = assemble(reads, damage_profile=profile)
    production_seconds = perf_counter() - start
    raw_graph = assemble_exact_unitigs(reads)
    start = perf_counter()
    conflicts = set()
    normalized, normalization = normalize(reads, profile, incompatible_pairs=conflicts)
    graph = assemble_exact_unitigs(normalized)
    try:
        constrained, diagnostics = extract(graph, conflicts, list(range(len(reads))))
    except ValueError as exc:
        return dict(seed=seed, panel=panel, coverage=depth, damage=damage,
                    error=error, failed=str(exc), safety_pass=False)
    candidate_seconds = perf_counter() - start
    scores, summary = {}, {}
    for name, topology in (('production', None), ('raw_exact', raw_graph),
                           ('normalized', graph), ('constrained', constrained)):
        pool = production if topology is None else evidence_pool(reads, topology)[0]
        polished, _ = project_raw_consensus(pool, profile)
        stages = [('layout', pool, None), ('consensus', pool, polished)]
        if topology is not None:
            provenance = replace(pool, derived=tuple(
                replace(record, raw_placements=placements)
                for record, placements in zip(pool.derived, pool.provenance_placements)))
            stages.append(('complete_provenance', provenance, polished))
        summary[name] = {}
        for stage, view, sequences in stages:
            metrics = score(view, refs, origins, sequences, damage_events=events,
                            include_coordinate_states=True)
            scores[name, stage] = metrics
            summary[name][stage] = compact(metrics)
    comparisons = {name: {stage: compare(scores[name, stage], scores['constrained', stage])
        for stage in ('layout', 'consensus')} for name in ('production', 'raw_exact', 'normalized')}
    return dict(seed=seed, panel=panel, coverage=depth, damage=damage, error=error,
        normalization=normalization, extraction=diagnostics, metrics=summary,
        comparisons=comparisons,
        safety_pass=all(not any(v.values()) for stages in comparisons.values() for v in stages.values()),
        production_assembly_seconds=production_seconds, candidate_assembly_seconds=candidate_seconds)


if __name__ == '__main__':
    paths = ('experiments/phase_constrained_validation.py', 'experiments/phase_constrained_paths.py',
        'experiments/phase_first_templates.py', 'experiments/controlled_assembly.py',
        'experiments/variable_length_validation.py', 'src/anvaya/exact_string_graph.py',
        'src/anvaya/phase_blocks.py', 'src/anvaya/raw_consensus.py')
    print(json.dumps(dict(kind='manifest', expected_cases=48, seed_role='consumed_development',
        source_sha256={p: hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths})), flush=True)
    for seed in (199001, 199002):
        for panel in ('unique', 'repeat', 'strains'):
            for depth in (2, 5, 10, 20):
                for damage, error in ((0, 0), (.25, .002)):
                    print(json.dumps(run(seed, panel, depth, damage, error)), flush=True)
