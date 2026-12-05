"""Frozen open-fork ordering trial; synthetic cases and saved baseline only."""
import hashlib
import json
from pathlib import Path

from ordered_unitig_extensions import SETTINGS
from quality_pre_layout_validation import run


if __name__ == '__main__':
    previous = Path('results/supported-unitig-joins-frozen-20261002-v3.jsonl')
    saved = {}
    with previous.open() as handle:
        for line in handle:
            row = json.loads(line)
            if 'panel' in row:
                saved[row['seed'],row['panel'],row['coverage'],row['damage'],row['error']] = row
    assert len(saved) == 48
    paths = list(Path('src/anvaya').glob('*.py')) + [Path('experiments') / name for name in
        ('ordered_unitig_extensions.py','ordered_extension_validation.py','supported_unitig_joins.py',
         'quality_pre_layout.py','quality_pre_layout_validation.py','controlled_assembly.py',
         'variable_length_validation.py','phase_first_validation.py')]
    print(json.dumps(dict(kind='manifest',settings=SETTINGS,expected_cases=48,seeds=[199001,199002],
        seed_role='consumed_development',baseline=str(previous),baseline_sha256=hashlib.sha256(previous.read_bytes()).hexdigest(),
        evaluation_origin_policy='existing complete ancestry and injected damage events',
        source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})),flush=True)
    results = []
    for seed in (199001,199002):
        for panel in ('unique','repeat','strains'):
            for depth in (2,5,10,20):
                for damage,error in ((0,0),(.25,.002)):
                    result = run(seed,panel,depth,damage,error,include_ordered=True)
                    old = saved[seed,panel,depth,damage,error]
                    for mode in ('production','raw_exact','quality_exact','supported_joins'):
                        assert result['outputs'][mode] == old['outputs'][mode]
                    assert result['join_audit'] == old['join_audit']
                    result['historical_baselines_unchanged'] = True
                    result['incremental_safety_pass'] = all(not any(delta.values())
                        for delta in result['comparisons']['supported_joins'].values())
                    results.append(result)
                    print(json.dumps(result),flush=True)
    benefit = any(r['continuity_benefit'] and r['damage'] for r in results)
    print(json.dumps(dict(kind='gate',cases=len(results),historical_baseline_checks_passed=len(results),
        incremental_safety_passed=sum(r['incremental_safety_pass'] for r in results),
        promotion_safety_passed=sum(r['coordinate_safety_pass'] for r in results),
        unchanged_output_cases=sum(r['ordered_outputs_unchanged'] for r in results),
        benefit_cases=sum(r['continuity_benefit'] for r in results),
        ordered_edges=sum(r['ordered_audit']['counts']['ordered_redundant_edges'] for r in results),
        incremental_gate_pass=all(r['incremental_safety_pass'] for r in results) and benefit,
        promotion_gate_pass=all(r['coordinate_safety_pass'] for r in results) and benefit)),flush=True)
