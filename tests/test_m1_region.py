"""Pinned M1 region: config consistency, synthetic extraction, and the real
reference when it is present locally (it is not committed)."""

import json
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from m1_region import CONFIG, extract_region, main, sequence_sha256

REFERENCE = Path(__file__).resolve().parents[1] / 'data/single-species/NC_000964.3.fasta'


def synthetic(root, length=3000, start=500, stop=2500):
    genome = ''.join(random.Random(6801).choices('ACGT', k=length))
    path = root / 'genome.fasta'
    path.write_text('>synthetic\n' + '\n'.join(
        genome[i:i + 60].lower() for i in range(0, length, 60)) + '\n')
    config = dict(reference=dict(accession='synthetic', length=length,
                                 sequence_sha256=sequence_sha256(genome)),
                  region=dict(start=start, stop=stop,
                              sequence_sha256=sequence_sha256(genome[start:stop])))
    return path, genome, config


class PinnedConfigTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads(CONFIG.read_text())

    def test_region_is_one_megabase_inside_the_genome(self):
        region, reference = self.config['region'], self.config['reference']
        self.assertEqual(reference['accession'], 'NC_000964.3')
        self.assertEqual(region['stop'] - region['start'], 1_000_000)
        self.assertTrue(0 <= region['start'] < region['stop'] <= reference['length'])

    def test_operon_flags_match_coordinates(self):
        region = self.config['region']
        inside = []
        for operon in self.config['rrna_operons']:
            genes = operon['genes'].values()
            self.assertEqual(operon['start'], min(a for a, _ in genes))
            self.assertEqual(operon['stop'], max(b for _, b in genes))
            contained = region['start'] <= operon['start'] and operon['stop'] <= region['stop']
            self.assertEqual(operon['in_region'], contained, operon['name'])
            if not contained:  # no operon is cut by a region boundary
                self.assertTrue(operon['stop'] <= region['start'] or operon['start'] >= region['stop'])
            else:
                inside.append(operon['name'])
        self.assertEqual(inside, ['rrnI', 'rrnH', 'rrnG', 'rrnE', 'rrnD'])


class ExtractionTests(unittest.TestCase):
    def test_extracts_pinned_interval_case_insensitively(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, genome, config = synthetic(Path(tmp))
            self.assertEqual(extract_region(path, config), genome[500:2500])

    def test_rejects_a_different_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, genome, config = synthetic(Path(tmp))
            changed = genome[:10] + ('A' if genome[10] != 'A' else 'C') + genome[11:]
            path.write_text('>synthetic\n' + changed + '\n')
            with self.assertRaisesRegex(ValueError, 'does not match'):
                extract_region(path, config)

    def test_rejects_a_wrong_region_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _, config = synthetic(Path(tmp))
            config['region']['sequence_sha256'] = '0' * 64
            with self.assertRaisesRegex(ValueError, 'region'):
                extract_region(path, config)

    def test_rejects_multiple_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, genome, config = synthetic(Path(tmp))
            path.write_text(f'>a\n{genome}\n>b\nACGT\n')
            with self.assertRaisesRegex(ValueError, 'one record'):
                extract_region(path, config)

    def test_cli_writes_fasta_and_refuses_existing_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path, genome, config = synthetic(root)
            config_path = root / 'config.json'
            config_path.write_text(json.dumps(config))
            output = root / 'region.fasta'
            main([str(path), '-o', str(output), '--config', str(config_path)])
            lines = output.read_text().splitlines()
            self.assertEqual(lines[0], '>synthetic_500_2500 0-based half-open [500,2500)')
            self.assertEqual(''.join(lines[1:]), genome[500:2500])
            with self.assertRaises(SystemExit):
                main([str(path), '-o', str(output), '--config', str(config_path)])


@unittest.skipUnless(REFERENCE.is_file(), 'NC_000964.3 reference is not present locally')
class RealReferenceTests(unittest.TestCase):
    def test_pinned_region_hash(self):
        config = json.loads(CONFIG.read_text())
        sequence = extract_region(REFERENCE, config)
        self.assertEqual(sequence_sha256(sequence), config['region']['sequence_sha256'])
        self.assertEqual(len(sequence), 1_000_000)


if __name__ == '__main__':
    unittest.main()
