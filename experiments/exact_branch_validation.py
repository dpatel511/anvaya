"""Frozen exact-branch safety/benefit trial; synthetic data only.

The clean cases run first. No threshold/seed replacement or damage variant.
Private origins use 0-based half-open coordinates and enter evaluation only.
"""
import hashlib
import json
from pathlib import Path

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from controlled_assembly import score
from exact_branch_reconciliation import SETTINGS, reconcile
from phase_first_validation import compact, compare
from quality_pre_layout import correct
from variable_length_validation import fixture


def run(seed, panel, depth, damage, error):
    refs, reads, origins, events, _ = fixture(seed, panel, damage, error, True, depth)
    snapshot = tuple(reads)
    rates = tuple(damage*.65**p for p in range(5))
    profile = DamageProfile(rates, rates)
    corrected, _ = correct(reads, profile)
    graph = assemble_exact_unitigs(corrected)
    candidate, audit = reconcile(graph, reads)
    pools = {}
    pools['production'], _ = assemble(reads, damage_profile=profile)
    for name, layout in (('raw_exact', assemble_exact_unitigs(reads)),
                         ('quality_exact', graph), ('exact_branches', candidate)):
        pools[name], placements = evidence_pool(reads, layout)
        assert placements['missing_raw_reads'] == 0
        assert tuple(r.raw for r in pools[name].records) == snapshot
        assert {p.read_index for ps in pools[name].provenance_placements for p in ps} == set(range(len(reads)))
        for record, ancestry in zip(pools[name].derived, pools[name].provenance_placements, strict=True):
            assert all(0 <= p.offset and p.offset+len(reads[p.read_index].sequence) <= len(record.current.sequence)
                       for p in ancestry)
    assert tuple(reads) == snapshot
    full, outputs = {}, {}
    for mode, pool in pools.items():
        polished, _ = project_raw_consensus(pool, profile)
        outputs[mode] = {}
        for stage, sequences in (('layout', None), ('consensus', polished)):
            metrics = score(pool, refs, origins, sequences, damage_events=events,
                reference_ambiguous_intervals=[(0,400,700),(0,1400,1700)] if panel == 'repeat' else [],
                include_coordinate_states=True)
            full[mode, stage] = metrics
            outputs[mode][stage] = compact(metrics)
    comparisons = {base: {stage: compare(full[base, stage], full['exact_branches', stage])
        for stage in ('layout', 'consensus')} for base in ('production','raw_exact','quality_exact')}
    if not audit['contractions']:
        assert candidate is graph
        for stage in ('layout', 'consensus'):
            assert full['quality_exact', stage] == full['exact_branches', stage]
    incremental = all(not any(delta.values()) for delta in comparisons['quality_exact'].values())
    promotion = all(not any(delta.values()) for stages in comparisons.values() for delta in stages.values())
    benefit = outputs['exact_branches']['consensus']['longest_exact_origin_contig'] > outputs['quality_exact']['consensus']['longest_exact_origin_contig']
    return dict(seed=seed,panel=panel,depth=depth,damage=damage,error=error,audit=audit,
        outputs=outputs,comparisons=comparisons,incremental_safety_pass=incremental,
        promotion_safety_pass=promotion,continuity_benefit=benefit)


if __name__ == '__main__':
    paths = list(Path('src/anvaya').glob('*.py')) + [Path('experiments') / name for name in
        ('exact_branch_reconciliation.py','exact_branch_validation.py','controlled_assembly.py',
         'quality_pre_layout.py','phase_first_validation.py','variable_length_validation.py')]
    print(json.dumps(dict(kind='manifest',settings=SETTINGS,expected_cases=48,seeds=[199001,199002],
        seed_role='consumed_development',evaluation_origin_policy='existing complete ancestry and injected damage events',
        source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})),flush=True)
    results = []
    for damage,error in ((0,0),(.25,.002)):
        for seed in (199001,199002):
            for panel in ('unique','repeat','strains'):
                for depth in (2,5,10,20):
                    result = run(seed,panel,depth,damage,error)
                    results.append(result)
                    print(json.dumps(result),flush=True)
    clean_benefit = any(r['continuity_benefit'] and not r['damage'] for r in results)
    print(json.dumps(dict(kind='gate',cases=len(results),
        incremental_safety_passed=sum(r['incremental_safety_pass'] for r in results),
        promotion_safety_passed=sum(r['promotion_safety_pass'] for r in results),
        contractions=sum(r['audit']['contractions'] for r in results),
        benefit_cases=sum(r['continuity_benefit'] for r in results),clean_benefit=clean_benefit,
        incremental_gate_pass=all(r['incremental_safety_pass'] for r in results) and clean_benefit,
        promotion_gate_pass=all(r['promotion_safety_pass'] for r in results) and clean_benefit)),flush=True)
