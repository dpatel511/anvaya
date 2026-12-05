"""Separate clean graph spelling failures from incomplete provenance scoring.

Synthetic only; coordinates are 0-based, half-open. The frozen score remains
the gate. Complete-provenance scores are supplemental, not permission to pass
that gate or to allocate ambiguous molecules as consensus votes.

Since the 2026-10-02 ancestry accounting repair, controlled_assembly.score()
always uses the pool's complete evaluation ancestry, so both views now give the
same score.
"""

from dataclasses import replace
import hashlib
import json
from pathlib import Path

from anvaya.damage_string_graph import assemble
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from controlled_assembly import score
from phase_first_validation import compact, compare
from variable_length_validation import fixture


def trace(seed, panel, coverage):
    references, reads, origins, events, _ = fixture(
        seed, panel, 0, 0, include_events=True, coverage=coverage)
    profile = DamageProfile((), ())
    production, _ = assemble(reads, damage_profile=profile)
    graph = assemble_exact_unitigs(reads)
    pool, diagnostics = evidence_pool(reads, graph)
    polished, _ = project_raw_consensus(pool, profile)
    # Evaluation-only view: never pass this pool into consensus or assembly.
    provenance_view = replace(pool, derived=tuple(
        replace(record, raw_placements=placements)
        for record, placements in zip(pool.derived, pool.provenance_placements)
    ))
    scores = {}
    for name, candidate, sequences in (
        ('production', production, project_raw_consensus(production, profile)[0]),
        ('frozen_exact', pool, polished),
        ('complete_provenance', provenance_view, polished),
    ):
        scores[name] = score(candidate, references, origins, sequences,
            damage_events=events, include_coordinate_states=True)
    disagreements = []
    for frozen, complete in zip(scores['frozen_exact']['contig_evidence'],
                                scores['complete_provenance']['contig_evidence']):
        if (frozen['provenance_category'], frozen['compatible_transform_count']) != (
                complete['provenance_category'], complete['compatible_transform_count']):
            disagreements.append(dict(contig_id=frozen['contig_id'],
                length=frozen['length'], frozen_category=frozen['provenance_category'],
                complete_category=complete['provenance_category'],
                frozen_exact_transforms=frozen['compatible_transform_count'],
                complete_exact_transforms=complete['compatible_transform_count']))
    incompatible = [dict(contig_id=c['contig_id'], length=c['length'],
        category=c['sequence_category'], transforms=c['transforms'])
        for c in scores['complete_provenance']['contig_evidence']
        if c['compatible_transform_count'] == 0]
    return dict(seed=seed, panel=panel, coverage=coverage, reads=len(reads),
        diagnostics=diagnostics, metrics={k: compact(v) for k, v in scores.items()},
        frozen_gate=compare(scores['production'], scores['frozen_exact']),
        supplemental_comparison=compare(scores['production'], scores['complete_provenance']),
        provenance_disagreements=disagreements, incompatible_contigs=incompatible)


if __name__ == '__main__':
    sources = ('experiments/clean_graph_trace.py', 'experiments/controlled_assembly.py',
               'experiments/variable_length_validation.py', 'src/anvaya/exact_string_graph.py',
               'src/anvaya/damage_string_graph.py', 'src/anvaya/raw_consensus.py')
    print(json.dumps(dict(kind='manifest', expected_cases=24,
        source_sha256={p: hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in sources})), flush=True)
    for seed in (199001, 199002):
        for panel in ('unique', 'repeat', 'strains'):
            for coverage in (2, 5, 10, 20):
                print(json.dumps(trace(seed, panel, coverage)), flush=True)
