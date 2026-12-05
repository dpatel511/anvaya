"""Synthetic fixtures only: geometry, stage attribution and trace reproduction."""

from dataclasses import asdict, replace
import json
from pathlib import Path
import random
import sys
import tempfile
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from bounded_damage_fixture import write_profile
from matched_fastq_benchmark import worker
from trace_exact_extensions import ROOT, _sha256_file, graph_trace, main, overlap_trace
from anvaya.exact_string_graph import assemble_exact_unitigs
from anvaya.reads import Read
from anvaya.sequences import reverse_complement


def reference():
    rng = random.Random(381920)
    return ''.join(rng.choice('ACGT') for _ in range(250))


class ExactExtensionTraceTests(unittest.TestCase):
    def test_linear_edges_are_spelled_and_reverse_mirrors_agree(self):
        seq = reference()
        reads = [Read('a', seq[:100]), Read('b', reverse_complement(seq[60:160])),
                 Read('c', seq[110:200])]
        graph = assemble_exact_unitigs(reads)
        rows = overlap_trace(reads, graph, range(3))
        self.assertTrue(rows)
        self.assertEqual({r['stage'] for r in rows}, {'spelled_in_unitig'})
        keys = {(r['source_raw'], r['target_raw'], r['source_reverse'],
                 r['target_reverse'], r['stage']) for r in rows}
        for source, target, sr, tr, stage in keys:
            self.assertIn((target, source, not tr, not sr, stage), keys)

    def test_transitive_edges_are_distinguished_from_discovery_loss(self):
        seq = reference()
        reads = [Read('a', seq[:100]), Read('b', seq[25:125]), Read('c', seq[50:150])]
        graph = assemble_exact_unitigs(reads)
        rows = overlap_trace(reads, graph, range(3))
        stages = {r['stage'] for r in rows if r['source_raw'] == 0 and r['target_raw'] == 2}
        self.assertEqual(stages, {'transitively_removed'})
        self.assertEqual(len(graph.unitigs), 1)

    def test_terminal_difference_is_not_an_exact_index_bug(self):
        seq = reference()
        altered = seq[:99] + next(base for base in 'ACGT' if base != seq[99])
        # A contained raw dovetail is exact, but extending to its maximal parent
        # exposes a terminal discrepancy outside that child. Do not call this an
        # indexing failure or authorize correction of a possible strain allele.
        reads = [Read('left_parent', altered), Read('right_parent', seq[60:160]),
                 Read('left_child', seq[10:95]), Read('right_child', seq[60:145])]
        for reverse_all in (False, True):
            oriented = [Read(r.name, reverse_complement(r.sequence) if reverse_all else r.sequence)
                        for r in reads]
            graph = assemble_exact_unitigs(oriented)
            rows = [r for r in overlap_trace(oriented, graph, range(4))
                    if r['source_raw'] == 2 and r['target_raw'] == 3]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]['raw_overlap'], 35)
            self.assertEqual(rows[0]['parent_overlap'], 40)
            self.assertEqual(rows[0]['stage'], 'parent_sequence_disagreement')
            self.assertEqual(len(rows[0]['parent_mismatches']), 1)
            self.assertEqual(rows[0]['source_reverse'], reverse_all)

    def test_oracle_detects_a_genuinely_missing_exact_candidate(self):
        seq = reference()
        reads = [Read('a', seq[:100]), Read('b', seq[60:160])]
        graph = assemble_exact_unitigs(reads)
        missing = replace(graph, candidate_edges=(), reduced_edges=())
        rows = overlap_trace(reads, missing, (0, 1))
        self.assertTrue(rows)
        self.assertEqual({r['stage'] for r in rows}, {'exact_parent_edge_absent'})
        self.assertTrue(all(not r['parent_mismatches'] for r in rows))

    def test_common_containment_parent_is_not_a_missing_extension(self):
        seq = reference()
        reads = [Read('parent', seq[:120]), Read('left', seq[10:90]),
                 Read('right', reverse_complement(seq[50:110]))]
        graph = assemble_exact_unitigs(reads)
        rows = overlap_trace(reads, graph, (1, 2))
        self.assertTrue(rows)
        self.assertEqual({r['stage'] for r in rows}, {'within_same_topology_node'})

    def test_branches_are_reported_without_changing_the_graph(self):
        seq = reference()
        variant = seq[40:105] + next(base for base in 'ACGT' if base != seq[105]) + seq[106:140]
        reads = [Read('a', seq[:90]), Read('b', seq[40:140]), Read('variant', variant)]
        graph = assemble_exact_unitigs(reads)
        original = asdict(graph)
        report = graph_trace(graph, range(len(graph.unitigs)), set(range(3)), reads)
        self.assertTrue(any(node['outdegree'] > 1 or node['indegree'] > 1
            for unitig in report['unitigs'] for node in unitig['layout']))
        self.assertEqual(asdict(graph), original)
        self.assertEqual([r['sequence'] for r in report['raw_observations']],
                         [r.sequence for r in reads])

    def test_cli_reproduces_saved_synthetic_sequences_and_provenance(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            seq = reference()
            reads = [seq[:100], seq[20:70], seq[60:160], seq[110:200]]
            fastq = root / 'reads.fq'
            fastq.write_text(''.join(f'@read_{i}\n{s}\n+\n' + 'D' * len(s) + '\n'
                                     for i, s in enumerate(reads)))
            profile = root / 'profile'
            write_profile(profile, .25)
            benchmark = root / 'benchmark'
            out = benchmark / 'raw_exact'
            out.mkdir(parents=True)
            worker(SimpleNamespace(input=fastq, max_reads=4, profile_prefix=profile,
                worker='raw_exact', output=out, min_length=31))
            manifest = dict(input=str(fastq), settings=dict(max_reads=4, min_length=31),
                input_scan=dict(reads=4), source_input_tool_sha256={str(p): _sha256_file(p)
                    for p in (fastq, *sorted((ROOT / 'src/anvaya').glob('*.py')))})
            (benchmark / 'manifest.json').write_text(json.dumps(manifest))
            output = root / 'trace.json'
            args = ['--benchmark', str(benchmark), '--contigs', 'unitig_1', '--output', str(output)]
            self.assertEqual(main(args), 0)
            report = json.loads(output.read_text())
            self.assertEqual(report['focused_raw_records'], 4)
            self.assertEqual(report['reads'], 4)
            self.assertIn('provenance match', report['reproduction'])
            self.assertIn('spelled_in_unitig', report['raw_overlap_stage_counts'])
            with self.assertRaisesRegex(ValueError, 'overwrite'):
                main(args)
            output.unlink()
            before = out / 'before.fasta'
            # Canonical spelling might reverse the reference; always corrupt a
            # nucleotide line rather than depending on canonical orientation.
            lines = before.read_text().splitlines()
            lines[1] = ('A' if lines[1][0] != 'A' else 'C') + lines[1][1:]
            before.write_text('\n'.join(lines) + '\n')
            with self.assertRaisesRegex(ValueError, 'does not reproduce'):
                main(args)
            self.assertFalse(output.exists())
            fastq.write_text(fastq.read_text() + '\n')
            with self.assertRaisesRegex(ValueError, 'input hash differs'):
                main(args)


if __name__ == '__main__':
    unittest.main()
