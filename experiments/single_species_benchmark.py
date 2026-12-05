"""User-run controlled single-species pilot; not a gargammel/empirical simulation.

Source intervals are 0-based, half-open on a linearized chromosome. Generation
streams FASTQ and private truth; only the single, known-small reference is loaded.
"""
import argparse
from contextlib import ExitStack
import csv
import gzip
import io
import json
from pathlib import Path
import random
import sys

from anvaya.carpedeam_backend import _sha256_file
from anvaya.reads import load_reads
from anvaya.sequences import reverse_complement
from bounded_damage_fixture import write_profile
from matched_fastq_benchmark import main as benchmark

ACCESSION = 'NC_000964.3'
GENOME_LENGTH = 4215606
SEED = 2026100101
BASES = 'ACGT'


def compressed_text(stack, path):
    # Stable gzip headers make reruns comparable by byte hash, not just content.
    raw = stack.enter_context(path.open('wb'))
    compressed = stack.enter_context(gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0))
    return stack.enter_context(io.TextIOWrapper(compressed, encoding='utf-8', newline=''))


def prepare(reference, output, *, smoke=False):
    records = load_reads(reference)
    if len(records) != 1 or len(records[0].sequence) < 125:
        raise ValueError('require one reference record of at least 125 bp')
    genome = records[0].sequence
    if set(genome) - set(BASES):
        raise ValueError('reference must contain only A/C/G/T; no silent base filtering')
    output.mkdir(parents=True, exist_ok=False)
    for arm, damage in (('clean', 0), ('damaged', .25)):
        (output / arm).mkdir()
        write_profile(output / arm / 'profile', damage)
    placement_rng = random.Random(SEED)
    damage_rng = random.Random(SEED + 1)
    error_rng = random.Random(SEED + 2)
    rates = tuple(.25 * .65 ** i for i in range(5))
    count = bases = damage_events = error_events = 0
    with ExitStack() as stack:
        handles = {arm: compressed_text(stack, output / arm / 'reads.fq.gz')
                   for arm in ('clean', 'damaged')}
        truth = csv.writer(compressed_text(stack, output / 'origins.tsv.gz'), delimiter='\t', lineterminator='\n')
        truth.writerow(['read', 'reference', 'start_0based', 'stop_exclusive', 'reverse'])
        events = csv.writer(compressed_text(stack, output / 'events.tsv.gz'), delimiter='\t', lineterminator='\n')
        events.writerow(['read', 'raw_position_0based', 'source_base', 'clean_base', 'damaged_base', 'sequencing_error'])
        while bases < 5 * len(genome) and (not smoke or count < 1000):
            length = placement_rng.randint(31, 125)
            start = placement_rng.randrange(len(genome) - length + 1)
            reverse = bool(placement_rng.randrange(2))
            source = genome[start:start + length]
            if reverse:
                source = reverse_complement(source)
            clean, damaged = list(source), list(source)
            qualities = [35] * length
            name = f'molecule_{count}'
            for position, base in enumerate(source):
                distance = position if base == 'C' else length - 1 - position
                if base in 'CG' and distance < len(rates) and damage_rng.random() < rates[distance]:
                    damaged[position] = 'T' if base == 'C' else 'A'
                    damage_events += 1
                error = error_rng.random() < .002
                if error:
                    shift = error_rng.randint(1, 3)
                    clean[position] = BASES[(BASES.index(clean[position]) + shift) % 4]
                    damaged[position] = BASES[(BASES.index(damaged[position]) + shift) % 4]
                    qualities[position] = 10
                    error_events += 1
                if clean[position] != base or damaged[position] != base:
                    events.writerow([name, position, base, clean[position], damaged[position], int(error)])
            quality = ''.join(chr(q + 33) for q in qualities)
            for arm, observed in (('clean', clean), ('damaged', damaged)):
                handles[arm].write(f'@{name}\n{"".join(observed)}\n+\n{quality}\n')
            truth.writerow([name, records[0].name.split()[0], start, start + length, int(reverse)])
            count += 1
            bases += length
    manifest = dict(reference=str(reference.resolve()), reference_record=records[0].name,
        reference_bases=len(genome), reads=count, bases_per_arm=bases, actual_depth=bases / len(genome),
        seed=SEED, nominal_depth=5, smoke=smoke, fragment_lengths=[31, 125],
        fragment_distribution='uniform; independent starts on linearized reference',
        five_prime_ct=rates, three_prime_ga=rates, sequencing_error_probability=.002,
        damage_events_before_sequencing=damage_events, shared_sequencing_error_positions=error_events,
        ordinary_quality=35, error_quality=10, python_version=sys.version,
        purpose='controlled mechanism pilot; not empirical or independent biological validation',
        limitations=['uniform lengths/coverage; not fitted to an ancient library',
            'no adapters, PCR duplicates, indels, strains or contamination',
            'chromosome is linearized; origin-spanning fragments are not simulated',
            'quality scores are idealized; known error positions get Q10',
            'QUAST uses sequence alignments, not the private molecule-origin truth',
            'smoke is operational only; coverage differs from full run'],
        sha256={str(p.resolve()): _sha256_file(p) for p in
            [reference, Path(__file__), Path(__file__).with_name('bounded_damage_fixture.py'),
             *sorted(output.rglob('*.gz')), *sorted(output.rglob('*.prof'))]})
    (output / 'generation.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--carpedeam', type=Path)
    parser.add_argument('--quast', type=Path)
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args(argv)
    if args.output.exists():
        raise ValueError(f'refusing to reuse output directory: {args.output}')
    records = load_reads(args.reference)
    if len(records) != 1 or records[0].name.split()[0] != ACCESSION or len(records[0].sequence) != GENOME_LENGTH:
        raise ValueError(f'require complete {ACCESSION}, {GENOME_LENGTH} bp; no replacement genome')
    del records
    if not args.smoke and args.quast is None:
        raise ValueError('full benchmark requires QUAST; accuracy cannot be silently skipped')
    for path in (args.carpedeam, args.quast):
        if path is not None and not path.is_file():
            raise ValueError(f'missing tool: {path}')
    manifest = prepare(args.reference, args.output / 'input', smoke=args.smoke)
    statuses = {}
    for arm in ('clean', 'damaged'):
        root = args.output / 'input' / arm
        command = ['--input', str(root / 'reads.fq.gz'), '--profile-prefix', str(root / 'profile'),
            '--output', str(args.output / arm), '--max-reads', str(manifest['reads']),
            '--arms', 'production', 'raw_exact', 'carpedeam', '--min-length', '31',
            '--timeout-seconds', '300' if args.smoke else '1800', '--memory-mib', '8192']
        if args.carpedeam:
            command += ['--carpedeam', str(args.carpedeam)]
        if not args.smoke:
            command += ['--reference', str(args.reference), '--metaquast', str(args.quast)]
        statuses[arm] = benchmark(command)
    (args.output / 'status.json').write_text(json.dumps(statuses, indent=2) + '\n')
    with (args.output / 'metrics.tsv').open('w') as destination:
        destination.write('condition\t' + (args.output / 'clean/metrics.tsv').read_text().splitlines()[0] + '\n')
        for arm in ('clean', 'damaged'):
            for row in (args.output / arm / 'metrics.tsv').read_text().splitlines()[1:]:
                destination.write(arm + '\t' + row + '\n')
    print((args.output / 'metrics.tsv').read_text(), end='')
    return int(any(statuses.values()))


if __name__ == '__main__':
    sys.exit(main())
