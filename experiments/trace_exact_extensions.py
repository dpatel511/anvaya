"""Trace a saved exact-graph extension without modifying assembly decisions.

Actual cohorts are user-run. The entire cohort builds the graph; selected contigs
only limit reporting. All offsets are 0-based; intervals are half-open.
"""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import asdict
import json
from pathlib import Path

from anvaya.carpedeam_backend import _sha256_file
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.reads import load_reads
from anvaya.sequences import reverse_complement


ROOT = Path(__file__).resolve().parents[1]


def overlap_trace(reads, graph, indices, minimum_overlap=30):
    """Small exhaustive raw-dovetail oracle, followed by containment projection.

    This is diagnostic, not another overlap finder for assembly. Missing proper
    parent edges remain missing; common parents do not imply extension permission.
    Alternative placements are retained, never selected as consensus votes.
    """
    indices = sorted(set(indices))
    if len(indices) > 256:
        raise ValueError('trace is limited to 256 focused raw records')
    placements = defaultdict(list)
    focus = set(indices)
    for p in graph.evidence_placements:
        if p.raw_index in focus:
            placements[p.raw_index].append(p)
    candidate = {(e.source, e.target): e for e in graph.candidate_edges}
    reduced = {(e.source, e.target): e for e in graph.reduced_edges}
    spelled = set()
    for unitig in graph.unitigs:
        nodes = [(node, reverse) for node, reverse, _ in unitig.layout]
        for source, target in zip(nodes, nodes[1:]):
            spelled.add((source, target))
            spelled.add(((target[0], not target[1]), (source[0], not source[1])))
    result = []
    for source_index in indices:
        for target_index in indices:
            if source_index == target_index:
                continue
            for source_reverse in (False, True):
                left = reads[source_index].sequence
                if source_reverse:
                    left = reverse_complement(left)
                for target_reverse in (False, True):
                    right = reads[target_index].sequence
                    if target_reverse:
                        right = reverse_complement(right)
                    # Maximal proper raw dovetail, independent of the index.
                    overlap = next((n for n in range(min(len(left), len(right)) - 1,
                        minimum_overlap - 1, -1) if left[-n:] == right[:n]), None)
                    if overlap is None:
                        continue
                    for source_p in placements[source_index]:
                        for target_p in placements[target_index]:
                            source = (source_p.topology_node, source_p.reverse != source_reverse)
                            target = (target_p.topology_node, target_p.reverse != target_reverse)
                            left_length = len(graph.topology_sequences[source[0]])
                            right_length = len(graph.topology_sequences[target[0]])
                            source_offset = (left_length - source_p.offset - len(left)
                                if source[1] else source_p.offset)
                            target_offset = (right_length - target_p.offset - len(right)
                                if target[1] else target_p.offset)
                            shift = source_offset + len(left) - overlap - target_offset
                            parent_overlap = left_length - shift
                            edge = candidate.get((source, target))
                            mismatches = []
                            proper = (source[0] != target[0] and shift > 0 and
                                      minimum_overlap <= parent_overlap < right_length)
                            if proper:
                                left_parent = graph.topology_sequences[source[0]]
                                right_parent = graph.topology_sequences[target[0]]
                                if source[1]:
                                    left_parent = reverse_complement(left_parent)
                                if target[1]:
                                    right_parent = reverse_complement(right_parent)
                                mismatches = [dict(source_position=shift + i, target_position=i,
                                    source_base=a, target_base=b)
                                    for i, (a, b) in enumerate(zip(left_parent[shift:],
                                        right_parent[:parent_overlap], strict=True)) if a != b]
                            if source == target and shift == 0:
                                stage = 'within_same_topology_node'
                            elif not proper:
                                stage = 'not_a_proper_parent_dovetail'
                            elif mismatches:
                                stage = 'parent_sequence_disagreement'
                            elif edge is None:
                                stage = 'exact_parent_edge_absent'
                            elif edge.shift != shift:
                                stage = 'alternative_maximal_parent_dovetail'
                            elif (source, target) not in reduced:
                                stage = 'transitively_removed'
                            elif (source, target) in spelled:
                                stage = 'spelled_in_unitig'
                            else:
                                stage = 'not_spelled_in_linear_output'
                            result.append(dict(source_raw=source_index, target_raw=target_index,
                                source_reverse=source_reverse, target_reverse=target_reverse,
                                raw_overlap=overlap, source_node=source, target_node=target,
                                parent_shift=shift, parent_overlap=parent_overlap,
                                parent_mismatches=mismatches, stage=stage))
    return result


def graph_trace(graph, unitig_indices, raw_indices, reads):
    focused = {p.topology_node for p in graph.evidence_placements if p.raw_index in raw_indices}
    candidate = [e for e in graph.candidate_edges
                 if e.source[0] in focused or e.target[0] in focused]
    reduced = {(e.source, e.target) for e in graph.reduced_edges}
    incoming = Counter(e.target for e in graph.reduced_edges)
    outgoing = Counter(e.source for e in graph.reduced_edges)
    paths = []
    for i in unitig_indices:
        layout = graph.unitigs[i].layout
        paths.append(dict(contig=f'unitig_{i + 1}', length=len(graph.unitigs[i].sequence),
            layout=[dict(node=n, reverse=r, offset=o, indegree=incoming[(n, r)],
                         outdegree=outgoing[(n, r)]) for n, r, o in layout]))
    nodes = focused | {n for e in candidate for n in (e.source[0], e.target[0])}
    raw_placements = [p for p in graph.evidence_placements if p.topology_node in nodes]
    raw_records = sorted({p.raw_index for p in raw_placements})
    overlaps = overlap_trace(reads, graph, raw_indices)
    return dict(unitigs=paths,
        topology_nodes=[dict(node=n, sequence=graph.topology_sequences[n]) for n in sorted(nodes)],
        raw_topology_placements=[asdict(p) for p in raw_placements],
        raw_observations=[dict(raw_index=i, name=reads[i].name, sequence=reads[i].sequence,
            qualities=reads[i].qualities, focused=i in raw_indices) for i in raw_records],
        incident_candidate_edges=[dict(**asdict(e), retained=(e.source, e.target) in reduced)
                                  for e in candidate],
        raw_overlap_stage_counts=dict(Counter(row['stage'] for row in overlaps)),
        raw_overlap_projections=overlaps,
        limitations=['Counts include correlated directed reverse-complement mirrors',
            'Focused exact overlaps do not enumerate inexact or <30 bp overlaps',
            'Parent absence may be a sequence discrepancy, not an index bug',
            'Branch degrees describe topology, not true strain ancestry',
            'No overlap thresholds, raw bases, evidence ownership or paths changed'])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark', type=Path, required=True)
    parser.add_argument('--contigs', required=True, help='comma-separated saved raw_exact unitig IDs')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(argv)
    if args.output.exists():
        raise ValueError('refusing to overwrite a trace')
    manifest_path = args.benchmark / 'manifest.json'
    manifest = json.loads(manifest_path.read_text())
    input_path = Path(manifest['input'])
    hashes = manifest['source_input_tool_sha256']
    if _sha256_file(input_path) != hashes[str(input_path)]:
        raise ValueError('input hash differs from saved benchmark')
    sources = {}
    for name, expected in hashes.items():
        if '/src/anvaya/' in name:
            path = ROOT / 'src/anvaya' / Path(name).name
            sources[str(path)] = _sha256_file(path)
            if sources[str(path)] != expected:
                raise ValueError(f'assembly source differs from saved benchmark: {path}')
    names = args.contigs.split(',')
    if any(not name.startswith('unitig_') or not name[7:].isdigit() for name in names):
        raise ValueError('use saved unitig identifiers')
    selected = sorted({int(name[7:]) - 1 for name in names})
    saved_provenance = set()
    with (args.benchmark / 'raw_exact/provenance.tsv').open() as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['contig'] in names:
                saved_provenance.add((row['contig'], int(row['raw_index']), row['read'],
                    int(row['offset_0based']), bool(int(row['reverse'])),
                    int(row['read_start_0based']), int(row['read_stop_exclusive'])))
    if {row[0] for row in saved_provenance} != set(names):
        raise ValueError('selected contig absent from saved provenance')
    raw_indices = {row[1] for row in saved_provenance}
    if len(raw_indices) > 256:
        raise ValueError('trace is limited to 256 focused raw records')
    reads = load_reads(input_path, maximum_reads=manifest['settings']['max_reads'])
    if len(reads) != manifest['input_scan']['reads']:
        raise ValueError('input record count differs from benchmark')
    print(f'rebuilding_unchanged_full_graph_reads={len(reads)}', flush=True)
    graph = assemble_exact_unitigs(reads)
    pool, placement_counts = evidence_pool(reads, graph)
    before = load_reads(args.benchmark / 'raw_exact/before.fasta')
    observed = {f'unitig_{i + 1}': u.sequence for i, u in enumerate(graph.unitigs)
                if len(u.sequence) >= manifest['settings']['min_length']}
    if observed != {r.name.split()[0]: r.sequence for r in before}:
        raise ValueError('rebuilt graph does not reproduce saved before.fasta')
    regenerated = {(f'unitig_{i + 1}', p.read_index, reads[p.read_index].name,
        p.offset, p.reverse, p.read_start, p.read_stop)
        for i in selected for p in pool.provenance_placements[i]}
    if regenerated != saved_provenance:
        raise ValueError('rebuilt focus provenance differs from benchmark')
    result = graph_trace(graph, selected, raw_indices, reads)
    result.update(reproduction='all saved before sequences and focused provenance match',
        input_sha256=_sha256_file(input_path), source_sha256=sources,
        trace_source_sha256=_sha256_file(Path(__file__)),
        benchmark_manifest_sha256=_sha256_file(manifest_path),
        before_sha256=_sha256_file(args.benchmark / 'raw_exact/before.fasta'),
        provenance_sha256=_sha256_file(args.benchmark / 'raw_exact/provenance.tsv'),
        reads=len(reads), focused_raw_records=len(raw_indices),
        graph_placement_counts=placement_counts)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(reproduction=result['reproduction'],
        focused_raw_records=len(raw_indices), stages=result['raw_overlap_stage_counts'])), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
