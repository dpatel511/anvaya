"""Fixed structural-regression gate; all simulated truth is evaluator-only."""
import hashlib
import json
from pathlib import Path

from port_preserving_topology import SETTINGS
from quality_pre_layout_validation import run


def safe(result,baselines=('raw_exact','quality_exact','supported_joins')):
    return all(not any(d.values()) for mode in baselines for d in result['comparisons'][mode].values())


if __name__ == '__main__':
    previous = Path('results/evidence-topology-frozen-20261013-v1.jsonl')
    with previous.open() as handle:
        saved = {(r['seed'],r['panel'],r['coverage'],r['damage'],r['error']):r
                 for line in handle if 'panel' in (r := json.loads(line))}
    assert len(saved) == 72
    fixed = {'experiments/controlled_assembly.py':'3170b3e0be5d8d158011425f86d69498cf748c11d86d9e2b19dafc34ad1e41c9',
             'experiments/quality_overlap_graph.py':'a815e1cd13a1663f4baeb2b02b6293888ad6e868d2e2cb669c2748e269e42cd5',
             'experiments/evidence_topology_normalization.py':'ff78a736914392afeb54dbfee1a9c2fc9b983572d9e94d225c01a9fd714652f3'}
    for p,expected in fixed.items():
        assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == expected
    paths = list(Path('src/anvaya').glob('*.py')) + [Path('experiments')/name for name in
        ('port_preserving_topology.py','port_preserving_validation.py','quality_pre_layout_validation.py',
         'quality_overlap_graph.py','evidence_topology_normalization.py','quality_pre_layout.py',
         'supported_unitig_joins.py','controlled_assembly.py','variable_length_validation.py','phase_first_validation.py')]
    print(json.dumps(dict(kind='manifest',settings=SETTINGS,seeds=[199001,199002],seed_role='consumed_development',
        expected_clean_cases=48,expected_damage_cases=0,saved_cases=72,baseline=str(previous),
        baseline_sha256=hashlib.sha256(previous.read_bytes()).hexdigest(),
        source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})),flush=True)
    clean,checked = [],0
    for seed in (199001,199002):
        for panel in ('unique','repeat','strains'):
            for depth in (2,5,10,20):
                for damage,error in ((0,0),(.25,.002),(0,.002)):
                    r = run(seed,panel,depth,damage,error,include_joins=True,include_quality_overlap=not damage,
                            include_normalization=not damage,include_ports=not damage)
                    old = saved[seed,panel,depth,damage,error]
                    for mode,stages in old['outputs'].items():
                        assert r['outputs'][mode] == stages
                    assert r['join_audit'] == old['join_audit']
                    if not damage:
                        assert r['overlap_audit'] == old['overlap_audit']
                        assert r['normalization_audit'] == old['normalization_audit']
                        r['clean_safety_pass'] = safe(r)
                        a,b = (r['outputs'][mode]['consensus'] for mode in ('port_preserving','supported_joins'))
                        r['substantial_continuity_benefit'] = a['n50'] >= 1.2*b['n50'] and a['longest_exact_origin_contig'] > b['longest_exact_origin_contig']
                        clean.append(r)
                    else:
                        r['candidate_status'] = 'not_evaluated_damage_scope'
                    checked += 1
                    r['saved_baselines_unchanged'] = True
                    print(json.dumps(r),flush=True)
    benefit = sum(r['substantial_continuity_benefit'] for r in clean if r['error'])
    print(json.dumps(dict(kind='gate',saved_baseline_checks_passed=checked,clean_candidate_cases=len(clean),damage_candidate_cases=0,
        clean_safety_passed=sum(safe(r) for r in clean),
        raw_exact_safety_passed=sum(safe(r,('raw_exact',)) for r in clean),
        quality_exact_safety_passed=sum(safe(r,('quality_exact',)) for r in clean),
        supported_joins_safety_passed=sum(safe(r,('supported_joins',)) for r in clean),
        production_safety_passed=sum(safe(r,('production',)) for r in clean),substantial_error_only_benefit_cases=benefit,
        clean_checkpoint_gate_pass=all(safe(r) for r in clean) and benefit > 0,production_promotion_authorized=False)),flush=True)
