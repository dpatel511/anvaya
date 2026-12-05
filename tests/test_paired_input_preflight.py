"""Generated FASTQs only; never execute empirical datasets."""

import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from paired_input_preflight import audit, checksum, main, pairs, records


class PairedInputPreflightTests(unittest.TestCase):
    def write(self, path, names, mate, sequence='ACGT'):
        opener = gzip.open if path.suffix == '.gz' else open
        with opener(path, 'wt') as handle:
            for name in names:
                handle.write(f'@{name}/{mate}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')

    def fixture(self, root):
        left, right = root / 'left.gz', root / 'right.gz'
        self.write(left, ['a', 'b'], 1)
        self.write(right, ['a', 'b'], 2)
        processed = root / 'processed'
        processed.mkdir()
        self.write(processed / 'merged.fq.gz', ['a'], 1)
        self.write(processed / 'unmerged_1.fq.gz', ['b'], 1)
        self.write(processed / 'unmerged_2.fq.gz', ['b'], 2)
        return left, right, processed

    def test_balanced_partitions_and_unchanged_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right, processed = self.fixture(Path(tmp))
            result = audit(left, right, left, right, processed)
            self.assertEqual(result['unchanged_subset_pairs'], 2)
            self.assertEqual(result['merged_molecules'], 1)
            self.assertEqual(result['unmerged_molecules'], 1)

    def test_mate_mismatch_count_and_swapped_labels(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right, _ = self.fixture(Path(tmp))
            for names, mate in ((['a'], 2), (['a', 'c'], 2), (['a', 'b'], 1)):
                self.write(right, names, mate)
                with self.assertRaises(ValueError):
                    list(pairs(left, right))

    def test_changed_source_quality_or_sequence_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left, right, processed = self.fixture(root)
            changed = root / 'changed.fq'
            self.write(changed, ['a', 'b'], 1, 'AGGT')
            with self.assertRaisesRegex(ValueError, 'changed'):
                audit(left, right, changed, right, processed)
            self.write(changed, ['a', 'b'], 1)
            changed.write_text(changed.read_text().replace('IIII', 'HHHH'))
            with self.assertRaisesRegex(ValueError, 'changed'):
                audit(left, right, changed, right, processed)

    def test_missing_or_double_counted_processed_molecule_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right, processed = self.fixture(Path(tmp))
            for names in ([], ['a', 'b']):
                self.write(processed / 'merged.fq.gz', names, 1)
                with self.assertRaisesRegex(ValueError, 'partitions'):
                    audit(left, right, left, right, processed)

    def test_bad_fastq_and_duplicate_ids_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right, processed = self.fixture(Path(tmp))
            left.write_bytes(b'@a\nACGT\n+\nI\n')
            # Plain input to exercise invalid quality without a gzip error.
            plain = Path(tmp) / 'bad.fq'
            plain.write_text('@a\nACGT\n+\nI\n')
            with self.assertRaises(ValueError):
                list(records(plain))
            self.write(left, ['a', 'a'], 1)
            self.write(right, ['a', 'a'], 2)
            with self.assertRaisesRegex(ValueError, 'duplicate subset'):
                audit(left, right, left, right, processed)

    def test_cli_checks_metadata_hashes_and_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left, right, processed = self.fixture(root)
            (processed / 'report.json').write_text(json.dumps(dict(command='synthetic', filtering_result={},
                summary=dict(before_filtering=dict(total_reads=4), after_filtering=dict(total_reads=1)))))
            (processed / 'fastp.log').write_text('synthetic')
            metadata = root / 'runs.tsv'
            metadata.write_text('run_accession\tfastq_md5\tfastq_bytes\nERR3579811\t' +
                ';'.join(checksum(p, 'md5') for p in (left, right)) + '\t' +
                ';'.join(str(p.stat().st_size) for p in (left, right)) + '\n')
            args = ['--left', str(left), '--right', str(right), '--original-left', str(left),
                '--original-right', str(right), '--processed', str(processed),
                '--metadata', str(metadata), '--output', str(root / 'audit.json')]
            main(args)
            self.assertIn(str(left), json.loads((root / 'audit.json').read_text())['sha256'])
            with self.assertRaisesRegex(ValueError, 'overwrite'):
                main(args)
            args[-1] = str(root / 'other.json')
            metadata.write_text(metadata.read_text().replace(checksum(left, 'md5'), '0' * 32))
            with self.assertRaisesRegex(ValueError, 'checksum'):
                main(args)
            self.assertFalse((root / 'other.json').exists())


if __name__ == '__main__':
    unittest.main()
