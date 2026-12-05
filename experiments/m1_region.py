"""Extract the pinned M1 benchmark region from NC_000964.3.

Coordinates are 0-based, half-open. Hashes are SHA256 of the uppercase
sequence without header or line breaks. The reference is checked against its
pinned length and hash before the region is cut, and the region against its own
hash afterwards.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile

from anvaya.reads import load_reads

CONFIG = Path(__file__).with_name('m1_benchmark.json')


def sequence_sha256(sequence):
    return hashlib.sha256(sequence.encode('ascii')).hexdigest()


def extract_region(reference, config):
    records = load_reads(reference)
    if len(records) != 1:
        raise ValueError('reference must contain exactly one record')
    genome, pinned = records[0].sequence, config['reference']
    if len(genome) != pinned['length'] or sequence_sha256(genome) != pinned['sequence_sha256']:
        raise ValueError(f"reference does not match pinned {pinned['accession']}")
    region = config['region']
    sequence = genome[region['start']:region['stop']]
    if sequence_sha256(sequence) != region['sequence_sha256']:
        raise ValueError('extracted region does not match its pinned SHA256')
    return sequence


def main(argv=None):
    parser = argparse.ArgumentParser(description='Write the pinned M1 region as FASTA.')
    parser.add_argument('reference', type=Path, help='NC_000964.3 FASTA')
    parser.add_argument('-o', '--output', type=Path, required=True, help='new FASTA path')
    parser.add_argument('--config', type=Path, default=CONFIG)
    args = parser.parse_args(argv)
    if args.output.exists():
        parser.error(f'output exists: {args.output}')
    config = json.loads(args.config.read_text())
    sequence = extract_region(args.reference, config)
    start, stop = config['region']['start'], config['region']['stop']
    name = f"{config['reference']['accession']}_{start}_{stop}"
    lines = [f'>{name} 0-based half-open [{start},{stop})']
    lines += [sequence[i:i + 80] for i in range(0, len(sequence), 80)]
    with tempfile.NamedTemporaryFile('w', dir=args.output.parent, delete=False,
                                     suffix='.tmp', newline='\n') as handle:
        handle.write('\n'.join(lines) + '\n')
    os.replace(handle.name, args.output)


if __name__ == '__main__':
    main()
