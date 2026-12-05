"""Counts and external-tool checks use freshly generated sequences only."""

import argparse
import gzip
import json
import os
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from taf016_damage_counts import run, summarize_counts
from anvaya.sequences import reverse_complement


class DamageCountsTests(unittest.TestCase):
    def test_counts_pool_numerators_not_unweighted_frequencies(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / 'counts.tsv'
            table.write_text('# mapDamage fixture\nChr\tEnd\tStd\tPos\tC\tG\tC>T\tG>A\n'
                'a\t5p\t+\t1\t10\t3\t2\t0\n'
                'a\t5p\t-\t1\t90\t3\t9\t0\n'
                'b\t3p\t+\t1\t0\t0\t0\t0\n')
            result = summarize_counts(table)
            indexed = {row['end']: row for row in result['pooled']}
            self.assertEqual(indexed['5p']['observed_frequency'], .11)
            self.assertEqual(indexed['5p']['distance_0based'], 0)
            self.assertIsNone(indexed['3p']['observed_frequency'])

    def test_invalid_counts_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / 'counts.tsv'
            table.write_text('Chr\tEnd\tStd\tPos\tC\tG\tC>T\tG>A\n'
                             'a\t5p\t+\t1\t0\t3\t1\t0\n')
            with self.assertRaisesRegex(ValueError, 'count'):
                summarize_counts(table)

    def tools(self, root):
        tools = dict(adapterremoval=Path('/root/miniforge3/envs/carpedeam-prep/bin/AdapterRemoval'),
            bwa=Path('/root/miniforge3/envs/anvaya/bin/bwa'),
            samtools=Path('/root/miniforge3/envs/anvaya/bin/samtools'),
            mapdamage=root / 'results/taf016-profile-tools-venv/bin/mapDamage')
        # os.access returns False for paths a non-root user cannot reach
        # (e.g. /root on CI runners); Path.is_file() raises PermissionError there.
        if any(not os.access(p, os.X_OK) for p in tools.values()):
            self.skipTest('external synthetic fixture requires verified WSL profiling tools')
        return tools

    def test_end_to_end_known_damage_on_both_orientations(self):
        repo = Path(__file__).resolve().parents[1]
        tools = self.tools(repo)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(929611)
            genome = list(''.join(rng.choices('ACGT', k=5000)))
            for i in range(40):
                start = 100 + i * 100
                genome[start], genome[start + 59] = 'C', 'G'
            genome = ''.join(genome)
            reference = root / 'reference.fa'
            reference.write_text('>synthetic\n' + genome + '\n')
            left, right = root / 'left.fq.gz', root / 'right.fq.gz'
            with gzip.open(left, 'wt') as a, gzip.open(right, 'wt') as b:
                for i in range(41):
                    source = i % 40  # one distinct ID with duplicate mapping coordinates
                    fragment = genome[100 + source * 100:160 + source * 100]
                    if source % 2:
                        fragment = reverse_complement(fragment)
                    if source % 3 == 0:
                        fragment = 'T' + fragment[1:-1] + 'A'
                    name = 'M_m0' if i == 0 else f'm{i}'
                    for handle, sequence, mate in ((a, fragment + 'AGATCGGAAGAGCAC', 1),
                        (b, reverse_complement(fragment) + 'AGATCGGAAGAGCGT', 2)):
                        handle.write(f'@{name}/{mate}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')
            args = argparse.Namespace(left=left, right=right, reference=reference,
                                      output=root / 'profile', **tools)
            run(args)
            result = json.loads((args.output / 'counts.json').read_text())
            rows = {(row['end'], row['distance_0based']): row for row in result['pooled']}
            for end in ('5p', '3p'):
                self.assertEqual(rows[end, 0]['opportunities'], 40)
                self.assertEqual(rows[end, 0]['substitutions'], 14)
            self.assertEqual(result['mapping']['eligible_after_duplicate_removal'], 40)
            manifest = json.loads((args.output / 'manifest.json').read_text())
            self.assertEqual(manifest['merged_molecules'], 41)
            self.assertEqual(manifest['merged_length_counts'], {'60': 41})
            self.assertEqual(result['mapping']['eligible_before_duplicate_removal'], 41)
            self.assertFalse(list(args.output.glob('*.prof')))
            self.assertFalse(Path(str(reference) + '.fai').exists())
            with self.assertRaisesRegex(ValueError, 'reuse'):
                run(args)

    def test_no_reference_support_stops_without_zero_profile(self):
        tools = self.tools(Path(__file__).resolve().parents[1])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fragment = ''.join(random.Random(929612).choices('ACGT', k=60))
            left, right = root / 'left.fq', root / 'right.fq'
            for path, seq, mate in ((left, fragment + 'AGATCGGAAGAGCAC', 1),
                (right, reverse_complement(fragment) + 'AGATCGGAAGAGCGT', 2)):
                path.write_text(f'@m/{mate}\n{seq}\n+\n' + 'I' * len(seq) + '\n')
            reference = root / 'reference.fa'
            reference.write_text('>unrelated\n' + 'G' * 2000 + '\n')
            args = argparse.Namespace(left=left, right=right, reference=reference,
                                      output=root / 'profile', **tools)
            with self.assertRaisesRegex(ValueError, 'no eligible mapped'):
                run(args)
            self.assertFalse((args.output / 'counts.json').exists())
            self.assertFalse(list(args.output.glob('*.prof')))


if __name__ == '__main__':
    unittest.main()
