"""Frozen clean-overlap development gate; origins enter scoring only."""
import hashlib
import json
from pathlib import Path

from quality_overlap_graph import SETTINGS
from quality_pre_layout_validation import run


def safety(result):
    return all(not any(delta.values()) for mode in ('raw_exact','quality_exact','supported_joins')
               for delta in result['comparisons'][mode].values())


def benefit(result):
    baseline = result['outputs']['supported_joins']['consensus']
    candidate = result['outputs']['quality_overlap']['consensus']
    return (candidate['n50'] >= 1.2*baseline['n50']
            and candidate['longest_exact_origin_contig'] > baseline['longest_exact_origin_contig'])


if __name__ == '__main__':
    previous = Path('results/supported-unitig-joins-frozen-20261002-v3.jsonl')
    saved = {}
    with previous.open() as handle:
        for line in handle:
            row = json.loads(line)
            if 'panel' in row:
                saved[row['seed'],row['panel'],row['coverage'],row['damage'],row['error']] = row
    assert len(saved) == 48
    paths = list(Path('src/anvaya').glob('*.py')) + [Path('experiments')/name for name in
        ('quality_overlap_graph.py','quality_overlap_validation.py','supported_unitig_joins.py',
         'quality_pre_layout.py','quality_pre_layout_validation.py','controlled_assembly.py',
         'variable_length_validation.py','phase_first_validation.py')]
    print(json.dumps(dict(kind='manifest',settings=SETTINGS,seed_role='consumed_development',
        seeds=[199001,199002],historical_cases=48,candidate_clean_cases=48,
        candidate_damage_cases=0,baseline=str(previous),
        baseline_sha256=hashlib.sha256(previous.read_bytes()).hexdigest(),
        source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})),flush=True)
    clean, historical = [],0
    for seed in (199001,199002):
        for panel in ('unique','repeat','strains'):
            for depth in (2,5,10,20):
                for damage,error in ((0,0),(.25,.002),(0,.002)):
                    result = run(seed,panel,depth,damage,error,include_joins=True,include_quality_overlap=not damage)
                    if (damage,error) != (0,.002):
                        old = saved[seed,panel,depth,damage,error]
                        for mode in ('production','raw_exact','quality_exact','supported_joins'):
                            assert result['outputs'][mode] == old['outputs'][mode]
                        assert result['join_audit'] == old['join_audit']
                        result['historical_baselines_unchanged'] = True
                        historical += 1
                    if not damage:
                        result['clean_safety_pass'] = safety(result)
                        result['substantial_continuity_benefit'] = benefit(result)
                        clean.append(result)
                    else:
                        result['candidate_status'] = 'not_evaluated_damage_scope'
                    print(json.dumps(result),flush=True)
    substantial = sum(r['substantial_continuity_benefit'] for r in clean if r['error'])
    print(json.dumps(dict(kind='gate',historical_baseline_checks_passed=historical,
        candidate_clean_cases=len(clean),candidate_damage_cases=0,
        clean_safety_passed=sum(r['clean_safety_pass'] for r in clean),
        all_baseline_safety_passed=sum(r['coordinate_safety_pass'] for r in clean),
        production_comparison_safety_passed=sum(all(not any(d.values())
            for d in r['comparisons']['production'].values()) for r in clean),
        substantial_error_only_benefit_cases=substantial,
        ordinary_physical_edges=sum(r['overlap_audit']['counts']['ordinary_physical_edges'] for r in clean),
        clean_checkpoint_gate_pass=all(r['clean_safety_pass'] for r in clean) and substantial > 0,
        production_promotion_authorized=False)),flush=True)
