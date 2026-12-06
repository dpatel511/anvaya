"""M1 read simulation: profile derivation, the damage step, the pinned config,
and an end-to-end run on a tiny reference when gargammel, ART and
AdapterRemoval are installed (they are not in CI)."""

import gzip
import json
import os
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from anvaya.raw_consensus import DamageProfile
from m1_reads import (CONFIG, art_amplicon, damage_sequence, main, nonincreasing, profile_from_misincorporation,
                      stage_seed, truncated_lognormal_mean, write_profile)
from m1_region import sequence_sha256

GARGAMMEL_BIN = Path(os.environ.get('M1_GARGAMMEL_BIN', '/root/miniforge3/envs/gargammel/bin'))
ADAPTERREMOVAL = Path(os.environ.get('M1_ADAPTERREMOVAL', '/root/miniforge3/envs/mapdamage/bin/AdapterRemoval'))
HEADER = 'Chr\tEnd\tStd\tPos\tA\tC\tG\tT\tTotal\tG>A\tC>T\tA>G\tT>C\n'


def misincorporation(path, rows):
    """rows: (end, strand, pos, A, C, G, T, G>A, C>T, A>G, T>C)."""
    lines = ['# mapDamage-like\n', HEADER]
    for end, strand, pos, a, c, g, t, ga, ct, ag, tc in rows:
        lines.append(f'chr\t{end}\t{strand}\t{pos}\t{a}\t{c}\t{g}\t{t}\t{a + c + g + t}\t{ga}\t{ct}\t{ag}\t{tc}\n')
    path.write_text(''.join(lines))


class ProfileTests(unittest.TestCase):
    def test_nonincreasing_pools_weighted_violators(self):
        for got, want in zip(nonincreasing([0.5, 0.2, 0.4, 0.1], [1, 1, 3, 1]), [0.5, 0.35, 0.35, 0.1]):
            self.assertAlmostEqual(got, want)
        self.assertEqual(nonincreasing([0.3, 0.2, 0.1], [1, 1, 1]), [0.3, 0.2, 0.1])

    def test_profile_subtracts_background_sums_strands_and_extends(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'misincorporation.txt'
            misincorporation(path, [
                # 5': C>T 30/100 and T>C 1/100 over both strands at position 1
                ('5p', '+', 1, 100, 50, 100, 50, 0, 15, 0, 0), ('5p', '-', 1, 100, 50, 100, 50, 0, 15, 0, 1),
                ('5p', '+', 2, 100, 100, 100, 100, 0, 5, 0, 0), ('5p', '-', 2, 100, 100, 100, 100, 0, 1, 0, 0),
                ('3p', '+', 1, 100, 100, 100, 100, 20, 0, 0, 0), ('3p', '-', 1, 100, 100, 100, 100, 20, 0, 0, 0),
                # background above the signal is clipped to zero
                ('3p', '+', 2, 100, 100, 100, 100, 0, 0, 5, 0), ('3p', '-', 2, 100, 100, 100, 100, 0, 0, 5, 0),
            ])
            profile = profile_from_misincorporation(path, positions=4)
        self.assertEqual(profile['5p'], [0.29, 0.03, 0.03, 0.03])
        self.assertEqual(profile['3p'], [0.2, 0.0, 0.0, 0.0])

    def test_profile_rejects_a_gap(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'misincorporation.txt'
            misincorporation(path, [('5p', '+', 2, 1, 1, 1, 1, 0, 0, 0, 0), ('3p', '+', 1, 1, 1, 1, 1, 0, 0, 0, 0)])
            with self.assertRaises(ValueError):
                profile_from_misincorporation(path, positions=4)

    def test_written_profile_is_read_back_exactly_by_anvaya(self):
        five, three = [0.346040, 0.1, 0.0], [0.335604, 0.2, 0.004]
        with tempfile.TemporaryDirectory() as tmp:
            write_profile(Path(tmp) / 'p', five, three)
            profile = DamageProfile.from_prefix(Path(tmp) / 'p')
        self.assertEqual(profile.five_prime_ct, tuple(five))
        self.assertEqual(profile.three_prime_ga, tuple(three))


class DamageTests(unittest.TestCase):
    def test_zero_profile_leaves_sequence_unchanged(self):
        sequence = 'ACGT' * 10
        self.assertEqual(damage_sequence(sequence, [0] * 40, [0] * 40, random.Random(1)), (sequence, []))

    def test_rates_are_indexed_from_each_molecule_end(self):
        # C at 5' distance 0 and G at 3' distance 0 only.
        sequence = 'CCGGCCGG'
        five, three = [1] + [0] * 7, [1] + [0] * 7
        self.assertEqual(damage_sequence(sequence, five, three, random.Random(1)), ('TCGGCCGA', [0, 7]))

    def test_constant_rate_applies_along_the_whole_molecule(self):
        # deamSim -profile damages only the nearer half; this step must not.
        rng, length, trials = random.Random(5), 60, 2000
        hits_c, hits_g = [0] * length, [0] * length
        for _ in range(trials):
            damaged, _ = damage_sequence('C' * length, [0.5] * length, [0] * length, rng)
            hits_c = [h + (b == 'T') for h, b in zip(hits_c, damaged)]
            damaged, _ = damage_sequence('G' * length, [0] * length, [0.5] * length, rng)
            hits_g = [h + (b == 'A') for h, b in zip(hits_g, damaged)]
        for hits in (hits_c, hits_g):
            for half in (hits[:30], hits[30:]):
                self.assertAlmostEqual(sum(half) / (30 * trials), 0.5, delta=0.02)

    def test_levels_with_one_seed_are_nested(self):
        sequence = ''.join(random.Random(3).choices('ACGT', k=150))
        rates = [0.3 * 0.9 ** i for i in range(150)]
        _, moderate = damage_sequence(sequence, rates, rates, random.Random(9))
        _, heavy = damage_sequence(sequence, [2 * r for r in rates], [2 * r for r in rates], random.Random(9))
        self.assertTrue(set(moderate) <= set(heavy))
        self.assertGreater(len(heavy), len(moderate))

    def test_amplicon_follows_adptsim_art_layout(self):
        comp = str.maketrans('ACGT', 'TGCA')
        rc = lambda s: s.translate(comp)[::-1]
        a1, a2 = 'AGATCGGAAGAGCACAC', 'AGATCGGAAGAGCGTCG'
        short = 'ACGTTTGGCCAAAC'
        amplicon = art_amplicon(short, a1, a2, 40, random.Random(1))
        self.assertEqual(len(amplicon), 80)
        self.assertTrue(amplicon[:40].startswith(short + a1))
        self.assertTrue(rc(amplicon[-40:]).startswith(rc(short) + a2))
        # Fragments at least one read long: adptSim writes the first and last
        # read-length bases (checked against adptSim 1.1.4 output).
        long = ''.join(random.Random(2).choices('ACGT', k=50))
        self.assertEqual(art_amplicon(long, a1, a2, 40, random.Random(1)), long[:40] + long[-40:])
        self.assertEqual(art_amplicon(short, a1, a2, 40, random.Random(3)),
                         art_amplicon(short, a1, a2, 40, random.Random(3)))

    def test_fragment_longer_than_profile_is_rejected(self):
        with self.assertRaises(ValueError):
            damage_sequence('ACGT', [0] * 3, [0] * 4, random.Random(1))


class ConfigTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads(CONFIG.read_text())

    def test_pinned_matrix_shape(self):
        self.assertEqual(len(set(self.config['seeds'])), 3)
        self.assertEqual(self.config['depths'], [5, 10, 20])
        self.assertEqual(self.config['damage']['levels'], {'none': 0, 'moderate': 1, 'heavy': 2})
        fragments = self.config['fragments']
        self.assertEqual((fragments['min'], fragments['max']), (30, 150))

    def test_profile_covers_the_longest_fragment_and_stays_a_probability(self):
        heavy = max(self.config['damage']['levels'].values())
        for name in ('five_prime_ct', 'three_prime_ga'):
            values = self.config['damage'][name]
            self.assertEqual(len(values), self.config['fragments']['max'])
            self.assertEqual(values, sorted(values, reverse=True))
            self.assertTrue(0 <= values[-1] and values[0] * heavy <= 1)

    def test_truncated_mean_matches_numeric_integration(self):
        from math import exp, log, pi, sqrt
        loc, scale = self.config['fragments']['loc'], self.config['fragments']['scale']
        density = lambda x: exp(-((log(x) - loc) / scale) ** 2 / 2) / (x * scale * sqrt(2 * pi))
        xs = [30 + 0.01 * i for i in range(12001)]
        weights = [density(x) for x in xs]
        numeric = sum(x * w for x, w in zip(xs, weights)) / sum(weights)
        self.assertAlmostEqual(truncated_lognormal_mean(loc, scale, 30, 150), numeric, places=2)

    def test_stage_seeds_are_stable_and_distinct(self):
        self.assertEqual(stage_seed(1, 5, 'art'), stage_seed(1, 5, 'art'))
        self.assertEqual(len({stage_seed(1, 5, s) for s in ('fragments', 'damage', 'art')}), 3)
        self.assertNotEqual(stage_seed(1, 5, 'art'), stage_seed(1, 10, 'art'))


@unittest.skipUnless(os.path.isfile(GARGAMMEL_BIN / 'fragSim') and os.path.isfile(ADAPTERREMOVAL),
                     'gargammel, ART or AdapterRemoval not installed')
class EndToEndTests(unittest.TestCase):
    def test_tiny_reference_is_reproducible_and_traceable(self):
        region = ''.join(random.Random(7001).choices('ACGT', k=20000))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'region.fa').write_text('>tiny\n' + '\n'.join(region[i:i + 80] for i in range(0, 20000, 80)) + '\n')
            (root / 'benchmark.json').write_text(json.dumps({'region': {'sequence_sha256': sequence_sha256(region)}}))
            outputs = []
            for name in ('a', 'b'):
                main(['generate', str(root / 'region.fa'), '-o', str(root / name), '--seeds', '11',
                      '--depths', '2', '--gargammel-bin', str(GARGAMMEL_BIN), '--adapterremoval', str(ADAPTERREMOVAL),
                      '--benchmark', str(root / 'benchmark.json')])
                outputs.append(json.loads((root / name / 'manifest.json').read_text()))
            self.assertEqual(outputs[0], outputs[1])
            run = outputs[0]['runs']['seed11/2x']
            self.assertEqual(set(run['sets']), {'none', 'moderate', 'heavy'})
            self.assertGreater(run['sets']['none']['merge_yield'], 0.95)
            # Every merged read is its fragment: same length and orientation,
            # differing only by planted damage and a few sequencing errors.
            comp = str.maketrans('ACGT', 'TGCA')
            base = root / 'a' / 'seed11' / '2x'
            for level in ('none', 'heavy'):
                truth = {}
                for line in (base / level / 'truth.tsv').read_text().splitlines()[1:]:
                    read, _, strand, start, stop, length, read_length, changed = line.split('\t')
                    truth[read] = (strand, int(start), int(stop), int(length), int(read_length),
                                   {int(i) for i in changed.split(',') if i})
                with gzip.open(base / level / 'reads.fastq.gz', 'rt') as handle:
                    records = handle.read().splitlines()
                errors = damaged = total = 0
                for header, sequence in zip(records[0::4], records[1::4]):
                    strand, start, stop, length, read_length, changed = truth[header[1:]]
                    self.assertEqual((len(sequence), read_length, stop - start), (length, length, length))
                    original = region[start:stop]
                    if strand == '-':
                        original = original.translate(comp)[::-1]
                    for i, (a, b) in enumerate(zip(original, sequence)):
                        if i in changed:
                            damaged += 1
                        elif a != b and b != 'N':
                            errors += 1
                    total += length
                    self.assertLessEqual(len(changed), length)
                self.assertLess(errors / total, 0.01)
                self.assertEqual(damaged > 0, level == 'heavy')


if __name__ == '__main__':
    unittest.main()
