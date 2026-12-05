"""Only small generated FASTQs are executed here; user datasets are excluded."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from bounded_damage_fixture import write_fastq, write_profile
from matched_fastq_benchmark import execute, length_metrics, main, validate_nested_cohort
from anvaya.reads import Read


class MatchedBenchmarkTests(unittest.TestCase):
    def test_length_metrics_include_short_records_and_empty_partitions(self):
        self.assertEqual(length_metrics([1000, 500, 100, 100])['n50'], 1000)
        self.assertEqual(length_metrics([1000, 500, 100, 100])['bases_ge500'], 1500)
        self.assertEqual(length_metrics([])['n50'], 0)
        self.assertAlmostEqual(length_metrics([10, 20])['aun'], 500 / 30)

    def fixture(self, root, count=12):
        reads = root / 'reads.fq'
        profile = root / 'profile'
        write_fastq(reads, count, 92851)
        write_profile(profile, .25)
        return ['--input', str(reads), '--profile-prefix', str(profile),
                '--output', str(root / 'benchmark'), '--max-reads', str(count)]

    def test_all_three_anvaya_arms_run_on_same_synthetic_cohort(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = self.fixture(root)
            nested = root / 'nested.fq'
            nested.write_text('\n'.join((root / 'reads.fq').read_text().splitlines()[:24]) + '\n')
            args += ['--nested-input', str(nested)]
            self.assertEqual(main(args), 0)
            result = json.loads((root / 'benchmark/summary.json').read_text())
            self.assertEqual(result['runs']['carpedeam']['status'], 'skipped')
            for name in ('production', 'raw_exact', 'constrained'):
                self.assertEqual(result['runs'][name]['status'], 'completed')
                metrics = result['metrics'][name]
                self.assertEqual(metrics['all']['contigs'],
                    metrics['supported']['contigs'] + metrics['unresolved']['contigs'])
            manifest = json.loads((root / 'benchmark/manifest.json').read_text())
            self.assertEqual(manifest['input_scan']['reads'], 12)
            self.assertEqual(manifest['accuracy_status'], 'not evaluated')
            self.assertIn('known synthetic', manifest['research_candidate'])
            self.assertEqual(manifest['nested_cohort']['retained_previous_reads'], 6)
            with self.assertRaisesRegex(ValueError, 'reuse'):
                main(args)

    def test_oversized_input_is_rejected_before_any_arm(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = self.fixture(root)
            args[-1] = '11'
            with self.assertRaisesRegex(ValueError, 'no silent truncation'):
                main(args)
            self.assertFalse((root / 'benchmark').exists())

    def test_quality_candidate_is_opt_in_and_audited(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = self.fixture(root) + ['--arms', 'quality_exact']
            self.assertEqual(main(args), 0)
            result = json.loads((root / 'benchmark/summary.json').read_text())
            self.assertEqual(result['runs']['quality_exact']['status'], 'completed')
            manifest = json.loads((root / 'benchmark/manifest.json').read_text())
            self.assertEqual(manifest['quality_pre_layout_candidate']['settings']['minimum_donors'], 3)
            self.assertTrue(any(path.endswith('quality_pre_layout.py')
                                for path in manifest['source_input_tool_sha256']))
            diagnostics = json.loads((root / 'benchmark/quality_exact/diagnostics.json').read_text())
            self.assertIn('quality_pre_layout', diagnostics)
            self.assertEqual(diagnostics['placements']['missing_raw_reads'], 0)

    def test_supported_join_candidate_retains_quality_stage_and_fingerprint(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.assertEqual(main(self.fixture(root) + ['--arms', 'supported_joins']), 0)
            result = json.loads((root / 'benchmark/summary.json').read_text())
            self.assertEqual(result['runs']['supported_joins']['status'], 'completed')
            manifest = json.loads((root / 'benchmark/manifest.json').read_text())
            self.assertEqual(manifest['supported_unitig_join_candidate']['settings']['passes'], 1)
            self.assertIsNotNone(manifest['quality_pre_layout_candidate'])
            self.assertTrue(any(path.endswith('supported_unitig_joins.py')
                                for path in manifest['source_input_tool_sha256']))
            diagnostics = json.loads((root / 'benchmark/supported_joins/diagnostics.json').read_text())
            self.assertIn('quality_pre_layout', diagnostics)
            self.assertIn('unitig_joins', diagnostics)
            self.assertEqual(diagnostics['placements']['missing_raw_reads'], 0)

    def test_joint_frontier_worker_matches_a_generated_indexed_positive_case(self):
        from test_ordered_unitig_extensions import fixture
        from anvaya.sequences import reverse_complement
        from anvaya.reads import load_reads
        reference, reads, _ = fixture()
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            path, profile = root/'reads.fq', root/'profile'
            path.write_text(''.join(f'@{r.name}\n{r.sequence}\n+\n'+''.join(chr(q+33) for q in r.qualities)+'\n' for r in reads))
            write_profile(profile,.25)
            args = ['--input',str(path),'--profile-prefix',str(profile),'--output',str(root/'benchmark'),
                    '--max-reads',str(len(reads)),'--arms','supported_joins','joint_frontier']
            self.assertEqual(main(args),0)
            summary = json.loads((root/'benchmark/summary.json').read_text())
            old = summary['metrics']['supported_joins']['all']
            new = summary['metrics']['joint_frontier']['all']
            self.assertLess(new['contigs'],old['contigs'])
            self.assertLess(new['bases'],old['bases'])
            self.assertGreater(new['n50'],old['n50'])
            output = load_reads(root/'benchmark/joint_frontier/consensus.fasta')
            self.assertEqual([r.sequence for r in output],[min(reference[:160],reverse_complement(reference[:160]))])
            manifest = json.loads((root/'benchmark/manifest.json').read_text())
            self.assertIsNotNone(manifest['joint_frontier_candidate'])
            self.assertIsNotNone(manifest['supported_unitig_join_candidate'])
            self.assertTrue(any(path.endswith('joint_frontier_consensus.py') for path in manifest['source_input_tool_sha256']))
            diagnostics = json.loads((root/'benchmark/joint_frontier/diagnostics.json').read_text())
            self.assertEqual(diagnostics['placements']['missing_raw_reads'],0)
            self.assertEqual(diagnostics['joint_frontier']['coalesced_contexts'],1)

    def test_selected_arms_exclude_rejected_candidate(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = self.fixture(root) + ['--arms', 'production', 'raw_exact']
            self.assertEqual(main(args), 0)
            result = json.loads((root / 'benchmark/summary.json').read_text())
            self.assertEqual(set(result['runs']), {'production', 'raw_exact'})
            self.assertFalse((root / 'benchmark/constrained').exists())
            manifest = json.loads((root / 'benchmark/manifest.json').read_text())
            self.assertEqual(manifest['research_candidate'], 'constrained candidate not run')
            args[-1] = 'production'
            with self.assertRaisesRegex(ValueError, 'distinct'):
                main(args)

    def test_duplicate_ids_do_not_become_independent_molecules(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            args = self.fixture(root, 2)
            path = root / 'reads.fq'
            text = path.read_text().splitlines()
            text[4] = text[0]
            path.write_text('\n'.join(text) + '\n')
            with self.assertRaisesRegex(ValueError, 'duplicate read identifiers'):
                main(args)

    def test_failed_and_timed_out_processes_keep_logs(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            result = execute([sys.executable, '-c', 'raise SystemExit(7)'], root / 'failure', 5, 512)
            self.assertEqual(result['status'], 'failed')
            self.assertEqual(result['returncode'], 7)
            result = execute([sys.executable, '-c', 'import time; time.sleep(5)'], root / 'timeout', 1, 512)
            self.assertEqual(result['status'], 'timeout')
            self.assertTrue((root / 'timeout/run.json').exists())

    def test_nesting_requires_original_bases_qualities_and_membership(self):
        old = Read('old', 'ACGT', (35,) * 4)
        larger = [old, Read('new', 'TGCA', (35,) * 4)]
        self.assertEqual(validate_nested_cohort(larger, [old])['added_reads'], 1)
        for changed in (Read('old', 'TCGT', (35,) * 4), Read('old', 'ACGT', (34,) * 4),
                        Read('missing', 'ACGT', (35,) * 4)):
            with self.assertRaisesRegex(ValueError, 'changed or omitted'):
                validate_nested_cohort(larger, [changed])
        with self.assertRaisesRegex(ValueError, 'must add'):
            validate_nested_cohort(larger, larger)


if __name__ == '__main__':
    unittest.main()
