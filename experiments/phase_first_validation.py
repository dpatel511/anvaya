"""Frozen development ladder for phase-first normalization, synthetic only.

Seeds 199001/199002 are consumed development fixtures. All reference coordinates
are 0-based, half-open; simulator truth enters evaluation only. No threshold
sweep, read filtering, singleton removal or unresolved-output substitution.
"""

import hashlib
import json
from pathlib import Path
from time import perf_counter

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from controlled_assembly import score
from phase_first_templates import normalize
from variable_length_validation import fixture


def compact(metrics):
    keep = ('n50', 'contigs', 'total_bases', 'resolved_unique_reference_bases',
            'nonduplicated_accuracy_mismatches',
            'nonduplicated_accuracy_discordant_reference_bases',
            'diagnostic_mosaic_contigs', 'missing_provenance_contigs')
    result = {key: metrics[key] for key in keep if key in metrics}
    result['longest_exact_origin_contig'] = max((c['length']
        for c in metrics['contig_evidence'] if c['compatible_transform_count'] > 0), default=0)
    return result


def compare(before, after):
    def states(metrics):
        return {(s['reference'], s['position_0based']): s['status']
                for s in metrics['nonduplicated_accuracy_coordinate_states']}
    old, new = states(before), states(after)
    return dict(
        lost_correct_coordinates=sum(status == 'concordant_correct'
            and new.get(position) != 'concordant_correct' for position, status in old.items()),
        new_discordant_coordinates=sum(status == 'discordant'
            and old.get(position) != 'discordant' for position, status in new.items()),
        new_incorrect_coordinates=sum(status == 'concordant_incorrect'
            and old.get(position) != 'concordant_incorrect' for position, status in new.items()),
        extra_mosaic_contigs=max(0, after['diagnostic_mosaic_contigs'] - before['diagnostic_mosaic_contigs']),
    )


def run(seed, panel, coverage, damage, error):
    references, reads, origins, events, _ = fixture(
        seed, panel, damage, error, include_events=True, coverage=coverage)
    rates = tuple(damage * .65 ** i for i in range(5))
    profile = DamageProfile(rates, rates)
    full, outputs = {}, {}
    for mode in ('production', 'raw_exact', 'phase_first'):
        started = perf_counter()
        diagnostics = {}
        if mode == 'production':
            pool, _ = assemble(reads, damage_profile=profile)
        else:
            normalized = reads
            if mode == 'phase_first':
                normalized, diagnostics = normalize(reads, profile)
            graph = assemble_exact_unitigs(normalized)
            # Use original bases/qualities for evidence, never corrected votes.
            pool, placements = evidence_pool(reads, graph)
            diagnostics['placements'] = placements
        assembled_seconds = perf_counter() - started
        polished, _ = project_raw_consensus(pool, profile)
        elapsed = perf_counter() - started
        stages = {}
        for stage, sequences in (('layout', None), ('consensus', polished)):
            metrics = score(pool, references, origins, sequences, damage_events=events,
                reference_ambiguous_intervals=[(0, 400, 700), (0, 1400, 1700)] if panel == 'repeat' else [],
                include_coordinate_states=True)
            full[mode, stage] = metrics
            stages[stage] = compact(metrics)
        outputs[mode] = dict(stages=stages, assembly_seconds=assembled_seconds,
                             elapsed_seconds=elapsed, diagnostics=diagnostics)
    comparisons = {baseline: {stage: compare(full[baseline, stage], full['phase_first', stage])
        for stage in ('layout', 'consensus')} for baseline in ('production', 'raw_exact')}
    safety = all(not any(values.values()) for stages in comparisons.values() for values in stages.values())
    runtime = outputs['phase_first']['elapsed_seconds'] <= 2 * outputs['production']['elapsed_seconds']
    return dict(seed=seed, panel=panel, coverage=coverage, damage=damage, error=error,
                reads=len(reads), outputs=outputs, comparisons=comparisons,
                coordinate_safety_pass=safety, runtime_pass=runtime)


if __name__ == '__main__':
    paths = ('experiments/phase_first_templates.py', 'experiments/phase_first_validation.py',
             'experiments/variable_length_validation.py', 'experiments/controlled_assembly.py',
             'src/anvaya/phase_blocks.py', 'src/anvaya/local_templates.py',
             'src/anvaya/exact_string_graph.py', 'src/anvaya/damage_string_graph.py',
             'src/anvaya/overlap_assembly.py', 'src/anvaya/overlap_index.py',
             'src/anvaya/raw_consensus.py')
    print(json.dumps(dict(kind='manifest', seed_role='consumed_development',
        seeds=[199001, 199002], coverages=[2, 5, 10, 20], panels=['unique', 'repeat', 'strains'],
        scenarios=[[0, 0], [.25, .002]], expected_cases=48,
        source_sha256={p: hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths})), flush=True)
    for seed in (199001, 199002):
        for panel in ('unique', 'repeat', 'strains'):
            for coverage in (2, 5, 10, 20):
                for damage, error in ((0, 0), (.25, .002)):
                    print(json.dumps(run(seed, panel, coverage, damage, error), sort_keys=True), flush=True)
