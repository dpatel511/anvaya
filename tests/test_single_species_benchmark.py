"""Tiny synthetic references only; no downloaded bacterial genome is executed."""
import csv
import gzip
import json
from pathlib import Path
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
import single_species_benchmark as pilot
from anvaya.reads import load_reads
from anvaya.raw_consensus import DamageProfile
from anvaya.sequences import reverse_complement


class SingleSpeciesBenchmarkTests(unittest.TestCase):
    def reference(self, root):
        rng = random.Random(24619)
        sequence = ''.join(rng.choice('ACGT') for _ in range(2400))
        path = root / 'synthetic.fasta'
        path.write_text('>synthetic\n' + sequence + '\n')
        return path, sequence

    def test_matched_molecules_truth_error_events_and_deterministic_hashes(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference, genome = self.reference(root)
            manifest = pilot.prepare(reference, root / 'first')
            pilot.prepare(reference, root / 'second')
            clean = load_reads(root / 'first/clean/reads.fq.gz')
            damaged = load_reads(root / 'first/damaged/reads.fq.gz')
            with gzip.open(root / 'first/origins.tsv.gz', 'rt') as handle:
                origins = list(csv.DictReader(handle, delimiter='\t'))
            with gzip.open(root / 'first/events.tsv.gz', 'rt') as handle:
                events = {(row['read'], int(row['raw_position_0based'])): row
                          for row in csv.DictReader(handle, delimiter='\t')}
            self.assertEqual(len(clean), manifest['reads'])
            self.assertEqual(len(clean), len(origins))
            self.assertEqual(len({r.name for r in clean}), len(clean))
            self.assertGreaterEqual(manifest['actual_depth'], 5)
            self.assertGreater(manifest['damage_events_before_sequencing'], 0)
            self.assertGreater(manifest['shared_sequencing_error_positions'], 0)
            self.assertTrue(any(int(row['reverse']) for row in origins))
            for before, after, origin in zip(clean, damaged, origins, strict=True):
                self.assertEqual(before.name, after.name)
                self.assertEqual(before.name, origin['read'])
                self.assertEqual(before.qualities, after.qualities)
                self.assertEqual(len(before.sequence), len(after.sequence))
                source = genome[int(origin['start_0based']):int(origin['stop_exclusive'])]
                if int(origin['reverse']):
                    source = reverse_complement(source)
                for position, base in enumerate(source):
                    event = events.get((before.name, position))
                    if event:
                        self.assertEqual(event['source_base'], base)
                        self.assertEqual(event['clean_base'], before.sequence[position])
                        self.assertEqual(event['damaged_base'], after.sequence[position])
                        if not int(event['sequencing_error']):
                            self.assertEqual(before.sequence[position], base)
                            self.assertTrue((base == 'C' and after.sequence[position] == 'T' and position < 5)
                                or (base == 'G' and after.sequence[position] == 'A' and len(source)-1-position < 5))
                    else:
                        self.assertEqual(before.sequence[position], base)
                        self.assertEqual(after.sequence[position], base)
            for arm in ('clean', 'damaged'):
                self.assertEqual((root / 'first' / arm / 'reads.fq.gz').read_bytes(),
                                 (root / 'second' / arm / 'reads.fq.gz').read_bytes())
                profile = DamageProfile.from_prefix(root / 'first' / arm / 'profile')
                self.assertEqual(profile.five_prime_ct[0], 0 if arm == 'clean' else .25)
            with self.assertRaises(FileExistsError):
                pilot.prepare(reference, root / 'first')

    def test_ambiguous_or_multiple_references_and_wrong_accession_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference, _ = self.reference(root)
            with self.assertRaisesRegex(ValueError, 'require complete'):
                pilot.main(['--reference', str(reference), '--output', str(root / 'out'), '--smoke'])
            self.assertFalse((root / 'out').exists())
            reference.write_text('>synthetic\n' + 'N' * 150 + '\n')
            with self.assertRaisesRegex(ValueError, 'A/C/G/T'):
                pilot.prepare(reference, root / 'out')
            reference.write_text('>one\n' + 'A' * 150 + '\n>two\n' + 'C' * 150 + '\n')
            with self.assertRaisesRegex(ValueError, 'one reference'):
                pilot.prepare(reference, root / 'out')

    def test_tiny_end_to_end_clean_and_damaged_run_without_constrained(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference, genome = self.reference(root)
            # Patch target identity solely to run a small generated reference.
            with patch.object(pilot, 'ACCESSION', 'synthetic'), patch.object(pilot, 'GENOME_LENGTH', len(genome)):
                command = ['--reference', str(reference), '--output', str(root / 'run'), '--smoke']
                self.assertEqual(pilot.main(command), 0)
                with self.assertRaisesRegex(ValueError, 'reuse'):
                    pilot.main(command)
            for arm in ('clean', 'damaged'):
                report = json.loads((root / 'run' / arm / 'summary.json').read_text())
                self.assertNotIn('constrained', report['runs'])
                self.assertEqual(report['runs']['production']['status'], 'completed')
                self.assertEqual(report['runs']['raw_exact']['status'], 'completed')
                self.assertEqual(report['runs']['carpedeam']['status'], 'skipped')
            self.assertTrue((root / 'run/metrics.tsv').read_text().startswith('condition\tarm\t'))

    def test_full_run_cannot_silently_skip_accuracy(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference, genome = self.reference(root)
            with patch.object(pilot, 'ACCESSION', 'synthetic'), patch.object(pilot, 'GENOME_LENGTH', len(genome)):
                with self.assertRaisesRegex(ValueError, 'requires QUAST'):
                    pilot.main(['--reference', str(reference), '--output', str(root / 'run')])
            self.assertFalse((root / 'run').exists())


if __name__ == '__main__':
    unittest.main()
