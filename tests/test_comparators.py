"""Frozen comparator recipes: the quality rescaling, the config, and every arm
run twice on a tiny fixture when the tools are installed (they are not in CI)."""

import json
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from anvaya.raw_consensus import DamageProfile
from comparators import CONFIG, main, rescale_qualities, run_arm
from m1_reads import damage_sequence, write_profile

ENVIRONMENTS = Path(sys.prefix).parent
INSTALLED = all((ENVIRONMENTS / path).is_file() for path in (
    'anvaya/bin/megahit', 'anvaya/bin/carpedeam', 'anvaya/bin/bwa', 'nfcore-mag/bin/freebayes'))
COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def fasta(path):
    records = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            records[name] = ''
        else:
            records[name] += line
    return records


class RescaleTests(unittest.TestCase):
    PROFILE = DamageProfile((.5, .1), (.4, .2))

    def test_only_possible_damage_is_lowered_at_both_ends(self):
        # 5' T at 0 and 1 use .5 and .1, 3' A at the last two use .2 and .4;
        # the A and T in the middle are beyond the profile.
        self.assertEqual(rescale_qualities('TTATAA', [40] * 6, False, self.PROFILE), [4, 10, 40, 40, 7, 5])
        self.assertEqual(rescale_qualities('ACGGCT', [40] * 6, False, self.PROFILE), [40] * 6)

    def test_reverse_read_is_rescaled_in_molecule_orientation(self):
        qualities = [40, 39, 38, 37, 36, 2]
        forward = rescale_qualities('TCATGA', qualities, False, self.PROFILE)
        reverse = rescale_qualities('TCATGA'.translate(COMPLEMENT)[::-1], qualities[::-1], True, self.PROFILE)
        self.assertEqual(reverse[::-1], forward)
        self.assertNotEqual(forward, qualities)

    def test_quality_never_rises_and_no_damage_changes_nothing(self):
        for quality in range(42):
            self.assertLessEqual(rescale_qualities('T', [quality], False, self.PROFILE)[0], quality)
        none = DamageProfile((0.,), (0.,))
        self.assertEqual(rescale_qualities('TA', [30, 0], False, none), [30, 0])


class InputTests(unittest.TestCase):
    def test_missing_input_and_existing_output_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'reads.fq').write_text('@r\nA\n+\nI\n')
            with self.assertRaisesRegex(SystemExit, 'needs exactly'):
                run_arm('bcftools', {'reads': root / 'reads.fq'}, root / 'out')
            self.assertFalse((root / 'out').exists())
            (root / 'out').mkdir()
            with self.assertRaisesRegex(SystemExit, 'output exists'):
                run_arm('megahit', {'reads': root / 'reads.fq'}, root / 'out')


@unittest.skipUnless(INSTALLED, 'comparator environments not installed')
class EndToEndTests(unittest.TestCase):
    def test_wrong_binary_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'reads.fq').write_text('@r\nA\n+\nI\n')
            config = json.loads(CONFIG.read_text())
            for field, change in (('versions', {'megahit --version': 'MEGAHIT v1.2'}), ('sha256', {'megahit': '0'})):
                changed = json.loads(json.dumps(config))
                changed['arms']['megahit'][field].update(change)
                (root / 'config.json').write_text(json.dumps(changed))
                with self.assertRaisesRegex(SystemExit, 'megahit'):
                    run_arm('megahit', {'reads': root / 'reads.fq'}, root / 'out', root / 'config.json')
                self.assertFalse((root / 'out').exists())

    def test_every_arm_works_and_repeats(self):
        rng = random.Random(8701)
        region = ''.join(rng.choices('ACGT', k=5000))
        five, three = ([.3 * .85 ** i for i in range(100)] for _ in range(2))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_profile(root / 'profile', five, three)
            with (root / 'reads.fq').open('w') as handle:
                for index in range(2000):
                    length = rng.randint(40, 100)
                    start = rng.randrange(len(region) - length + 1)
                    molecule = region[start:start + length]
                    if rng.random() < .5:
                        molecule = molecule.translate(COMPLEMENT)[::-1]
                    molecule = damage_sequence(molecule, five, three, rng)[0]
                    handle.write(f'@r{index}\n{molecule}\n+\n{"I" * length}\n')
            # Consensus arms get the true sequence with four planted errors.
            errors = {1000: 'transition', 2000: 'transition', 3000: 'transversion', 4000: 'transversion'}
            draft = list(region)
            for position, kind in errors.items():
                draft[position] = {'transition': dict(zip('ACGT', 'GTAC')),
                                   'transversion': dict(zip('ACGT', 'CATG'))}[kind][draft[position]]
            (root / 'draft.fa').write_text(f'>draft\n{"".join(draft)}\n')
            given = dict(reads=root / 'reads.fq', contigs=root / 'draft.fa', profile=root / 'profile')
            for name, arm in json.loads(CONFIG.read_text())['arms'].items():
                with self.subTest(arm=name):
                    manifests = []
                    for run in ('a', 'b'):
                        out = root / f'{name}-{run}'
                        main(['run', name, '-o', str(out), '--environments', str(ENVIRONMENTS),
                              *(text for key in arm['inputs'] for text in (f'--{key}', str(given[key])))])
                        manifests.append(json.loads((out / 'manifest.json').read_text()))
                    self.assertEqual(manifests[0], manifests[1])
                    contigs = fasta(out / 'contigs.fasta')
                    if 'contigs' in arm['inputs']:
                        self.assertEqual([p for p in errors if contigs['draft'][p] != region[p]], [])
                    else:
                        self.assertGreater(max(map(len, contigs.values())), 500)
                        self.assertGreaterEqual(min(map(len, contigs.values())), 100)


if __name__ == '__main__':
    unittest.main()
