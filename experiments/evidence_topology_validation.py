"""Fixed topology-normalization gate; evaluator truth never enters the route."""
import hashlib
import json
from pathlib import Path

from evidence_topology_normalization import SETTINGS
from quality_pre_layout_validation import run


def safety(result,baselines=('raw_exact','quality_exact','supported_joins')):
    return all(not any(delta.values()) for mode in baselines
               for delta in result['comparisons'][mode].values())


def benefit(result):
    old,new = (result['outputs'][mode]['consensus'] for mode in ('supported_joins','normalized_topology'))
    return new['n50'] >= 1.2*old['n50'] and new['longest_exact_origin_contig'] > old['longest_exact_origin_contig']


if __name__ == '__main__':
    previous = Path('results/quality-overlap-frozen-20261012-v2.jsonl')
    with previous.open() as handle:
        saved = { (r['seed'],r['panel'],r['coverage'],r['damage'],r['error']):r
                 for line in handle if 'panel' in (r := json.loads(line)) }
    assert len(saved) == 72
    proposal_source = Path('experiments/quality_overlap_graph.py')
    assert hashlib.sha256(proposal_source.read_bytes()).hexdigest() == 'a815e1cd13a1663f4baeb2b02b6293888ad6e868d2e2cb669c2748e269e42cd5'
    paths = list(Path('src/anvaya').glob('*.py')) + [Path('experiments')/name for name in
        ('evidence_topology_normalization.py','evidence_topology_validation.py','quality_overlap_graph.py',
         'quality_pre_layout_validation.py','quality_pre_layout.py','supported_unitig_joins.py',
         'controlled_assembly.py','variable_length_validation.py','phase_first_validation.py')]
    print(json.dumps(dict(kind='manifest',settings=SETTINGS,seeds=[199001,199002],
        seed_role='consumed_development',clean_candidate_cases=48,damage_candidate_cases=0,
        saved_cases=72,baseline=str(previous),baseline_sha256=hashlib.sha256(previous.read_bytes()).hexdigest(),
        source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})),flush=True)
    clean,checked = [],0
    for seed in (199001,199002):
        for panel in ('unique','repeat','strains'):
            for depth in (2,5,10,20):
                for damage,error in ((0,0),(.25,.002),(0,.002)):
                    result = run(seed,panel,depth,damage,error,include_joins=True,
                                 include_quality_overlap=not damage,include_normalization=not damage)
                    old = saved[seed,panel,depth,damage,error]
                    for mode,stages in old['outputs'].items():
                        assert result['outputs'][mode] == stages
                    assert result['join_audit'] == old['join_audit']
                    if not damage:
                        assert result['overlap_audit'] == old['overlap_audit']
                        result['clean_safety_pass'] = safety(result)
                        result['substantial_continuity_benefit'] = benefit(result)
                        clean.append(result)
                    else:
                        result['candidate_status'] = 'not_evaluated_damage_scope'
                    checked += 1
                    result['saved_baselines_unchanged'] = True
                    print(json.dumps(result),flush=True)
    gain = sum(r['substantial_continuity_benefit'] for r in clean if r['error'])
    print(json.dumps(dict(kind='gate',saved_baseline_checks_passed=checked,clean_candidate_cases=len(clean),
        damage_candidate_cases=0,clean_safety_passed=sum(safety(r) for r in clean),
        raw_exact_safety_passed=sum(safety(r,('raw_exact',)) for r in clean),
        quality_exact_safety_passed=sum(safety(r,('quality_exact',)) for r in clean),
        supported_joins_safety_passed=sum(safety(r,('supported_joins',)) for r in clean),
        production_safety_passed=sum(safety(r,('production',)) for r in clean),
        substantial_error_only_benefit_cases=gain,
        clean_checkpoint_gate_pass=all(safety(r) for r in clean) and gain > 0,
        production_promotion_authorized=False)),flush=True)
