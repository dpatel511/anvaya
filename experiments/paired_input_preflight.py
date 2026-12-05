"""User-run provenance check only; never assemble, correct or select reads.

The dependency-free scanner deliberately accepts only four-line FASTQ (the ENA
files and fastp outputs used here). No streaming FASTQ library is installed in
the existing execution environments. Multiline FASTQ is rejected, not guessed.
"""

import argparse
from collections import Counter
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path


def records(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        while header := handle.readline():
            sequence, separator, quality = (handle.readline().rstrip('\r\n') for _ in range(3))
            if not header.startswith('@') or not header[1:].strip() or not separator.startswith('+') or not sequence:
                raise ValueError(f'{path}: expected complete four-line FASTQ')
            if len(sequence) != len(quality) or any(not 33 <= ord(c) <= 126 for c in quality):
                raise ValueError(f'{path}: invalid FASTQ quality')
            name = header[1:].split()[0]
            fields = header[1:].split()
            mate = int(name[-1]) if name.endswith(('/1', '/2')) else None
            if mate is not None:
                name = name[:-2]
            if len(fields) > 1 and fields[1].startswith(('1:', '2:')):
                annotated = int(fields[1][0])
                if mate is not None and annotated != mate:
                    raise ValueError(f'{path}: conflicting mate annotations')
                mate = annotated
            yield name, mate, sequence, quality


def pairs(left, right):
    for a, b in zip_longest(records(left), records(right)):
        if a is None or b is None or a[0] != b[0]:
            raise ValueError('mate count or molecule identifier mismatch')
        if a[1] not in (None, 1) or b[1] not in (None, 2):
            raise ValueError('swapped mate labels')
        yield a, b


def fingerprint(pair):
    return hashlib.sha256('\0'.join(r[2] + '\0' + r[3] for r in pair).encode()).hexdigest()


def checksum(path, algorithm='sha256'):
    digest = hashlib.new(algorithm)
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def audit(left, right, original_left, original_right, processed):
    selected, lengths = {}, Counter()
    for pair in pairs(left, right):
        name = pair[0][0]
        if name in selected:
            raise ValueError('duplicate subset molecule identifier')
        selected[name] = fingerprint(pair)
        lengths.update(len(r[2]) for r in pair)
    if not selected:
        raise ValueError('empty paired subset')
    matched, source_count = set(), 0
    for pair in pairs(original_left, original_right):
        source_count += 1
        name = pair[0][0]
        if name in selected:
            if name in matched or fingerprint(pair) != selected[name]:
                raise ValueError('subset changed or duplicates source sequence/quality')
            matched.add(name)
    if matched != selected.keys():
        raise ValueError('subset molecule absent from original paired files')
    merged, unmerged, processed_lengths = set(), set(), Counter()
    for record in records(processed / 'merged.fq.gz'):
        if record[0] in merged:
            raise ValueError('duplicate merged molecule identifier')
        merged.add(record[0])
        processed_lengths.update([len(record[2])])
    for pair in pairs(processed / 'unmerged_1.fq.gz', processed / 'unmerged_2.fq.gz'):
        if pair[0][0] in unmerged:
            raise ValueError('duplicate unmerged molecule identifier')
        unmerged.add(pair[0][0])
        processed_lengths.update(len(r[2]) for r in pair)
    if merged & unmerged or merged | unmerged != selected.keys():
        raise ValueError('processed partitions lose, invent or duplicate source molecules')
    return dict(source_pairs=source_count, subset_pairs=len(selected),
        unchanged_subset_pairs=len(matched), merged_molecules=len(merged),
        unmerged_molecules=len(unmerged), source_read_lengths=dict(sorted(lengths.items())),
        processed_record_lengths=dict(sorted(processed_lengths.items())),
        damage_profile_status='not verified; no assembly authorized by this report',
        limitations=['IDs establish sequencing-pair identity, not PCR deduplication.',
                     'Merge geometry, physical ends and correction accuracy are not verified.'])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('left', 'right', 'original-left', 'original-right', 'processed', 'metadata', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    args = parser.parse_args(argv)
    if args.output.exists():
        raise ValueError('refusing to overwrite preflight report')
    # Check the archive download identity before interpreting subset provenance.
    import csv
    with args.metadata.open() as handle:
        row = next(r for r in csv.DictReader(handle, delimiter='\t') if r['run_accession'] == 'ERR3579811')
    originals = [args.original_left, args.original_right]
    for path, expected, size in zip(originals, row['fastq_md5'].split(';'), row['fastq_bytes'].split(';'), strict=True):
        if path.stat().st_size != int(size) or checksum(path, 'md5') != expected:
            raise ValueError(f'{path}: ENA download checksum/size mismatch')
    result = audit(args.left, args.right, *originals, args.processed)
    paths = [args.left, args.right, *originals, args.metadata, Path(__file__),
             *(args.processed / name for name in ('merged.fq.gz', 'unmerged_1.fq.gz', 'unmerged_2.fq.gz', 'report.json', 'fastp.log'))]
    result['sha256'] = {str(p): checksum(p) for p in paths}
    result['archive_metadata'] = row
    report = json.loads((args.processed / 'report.json').read_text())
    result['processing_command'] = report['command']
    result['processing_summary'] = report['filtering_result']
    if report['summary']['before_filtering']['total_reads'] != result['subset_pairs'] * 2:
        raise ValueError('fastp report input count does not match subset')
    if report['summary']['after_filtering']['total_reads'] != result['merged_molecules']:
        raise ValueError('fastp merged-only report count does not match output')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('source_pairs', 'subset_pairs', 'merged_molecules', 'unmerged_molecules', 'damage_profile_status')}, indent=2))


if __name__ == '__main__':
    main()
