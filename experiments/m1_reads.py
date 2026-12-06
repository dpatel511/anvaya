"""Simulate the M1 read matrix: gargammel fragSim fragments, damage from a
pinned profile, adapters in adptSim's ART layout, ART paired reads,
AdapterRemoval merging.

Damage is applied here, not by deamSim: deamSim -profile applies each base's
nearer-end file only (measured 2026-12-06: a constant 5p C>T rate of 0.5 gave
0.5 on positions 1-30 of 60 bp fragments and 0 on 31-60), while Anvaya's
oracle model applies 5' C>T and 3' G>A along the whole molecule. Every C turns
to T with five_prime[i] and every G to A with three_prime[n - 1 - i], i being
the 0-based position from the fragment's 5' end. The profile files written
next to each read set are that exact model, supplied as the oracle.

Coordinates are 0-based, half-open throughout (fragSim headers included).
"""

import argparse
import gzip
import hashlib
import json
from math import erf, exp, log, sqrt
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

from m1_region import CONFIG as BENCHMARK, sequence_sha256

CONFIG = Path(__file__).with_name('m1_reads.json')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
COLUMNS = [f'{a}>{b}' for a in 'ACGT' for b in 'ACGT' if a != b]
TOOLS = ('fragSim', 'art_illumina', 'samtools')
FINAL = ('reads.fastq.gz', 'truth.tsv', 'profile5p.prof', 'profile3p.prof', 'art.log',
         'AdapterRemoval.log', 'ar.settings')


def nonincreasing(values, weights):
    """Weighted least-squares non-increasing fit (pool adjacent violators)."""
    blocks = []
    for value, weight in zip(values, weights):
        blocks.append([value, weight, 1])
        while len(blocks) > 1 and blocks[-2][0] < blocks[-1][0]:
            v2, w2, n2 = blocks.pop()
            v1, w1, n1 = blocks.pop()
            blocks.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, n1 + n2])
    return [value for value, _, count in blocks for _ in range(count)]


def profile_from_misincorporation(path, positions=150, digits=6):
    """5' C>T and 3' G>A from a mapDamage misincorporation.txt.

    Per 1-based position up to `positions`, strands and references are summed.
    The reverse transition (T>C at 5', A>G at 3') is subtracted as background,
    negatives become 0, the curve is made non-increasing (weighted by C or G
    counts) and its last value is carried out to `positions`.
    """
    counts = {}
    with open(path, encoding='utf-8') as handle:
        rows = (line.rstrip('\n').split('\t') for line in handle if not line.startswith('#'))
        header = next(rows)
        index = {name: i for i, name in enumerate(header)}
        for row in rows:
            key = (row[index['End']], int(row[index['Pos']]))
            total = counts.setdefault(key, dict.fromkeys(('A', 'C', 'G', 'T', 'C>T', 'T>C', 'G>A', 'A>G'), 0))
            for name in total:
                total[name] += int(row[index[name]])
    profile = {}
    for end, (base, change, other, reverse) in (('5p', ('C', 'C>T', 'T', 'T>C')), ('3p', ('G', 'G>A', 'A', 'A>G'))):
        measured = sorted(pos for e, pos in counts if e == end and pos <= positions
                          and counts[(e, pos)][base] and counts[(e, pos)][other])
        if not measured or measured != list(range(1, len(measured) + 1)):
            raise ValueError(f'{path}: {end} needs observed bases at positions 1..n')
        rows = [counts[(end, pos)] for pos in measured]
        rates = [max(0.0, r[change] / r[base] - r[reverse] / r[other]) for r in rows]
        fitted = nonincreasing(rates, [r[base] for r in rows])
        fitted += [fitted[-1]] * (positions - len(fitted))
        profile[end] = [round(value, digits) for value in fitted]
    return profile


def write_profile(prefix, five_prime, three_prime):
    """Write {prefix}5p.prof and {prefix}3p.prof in the 12-column format."""
    for end, column, values in (('5p', 'C>T', five_prime), ('3p', 'G>A', three_prime)):
        lines = ['\t'.join(COLUMNS)]
        for value in values:
            row = ['0'] * 12
            row[COLUMNS.index(column)] = repr(float(value))
            lines.append('\t'.join(row))
        Path(f'{prefix}{end}.prof').write_text('\n'.join(lines) + '\n', newline='\n')


def damage_sequence(sequence, five_prime, three_prime, rng):
    """Return the damaged sequence and the 0-based positions changed.

    One uniform draw per C and per G, whatever the rate, so arms that share a
    seed are nested: every site damaged at rate p is damaged at any rate >= p.
    """
    length = len(sequence)
    if length > min(len(five_prime), len(three_prime)):
        raise ValueError('fragment is longer than the damage profile')
    bases, changed = list(sequence), []
    for i, base in enumerate(sequence):
        if base == 'C':
            if rng.random() < five_prime[i]:
                bases[i] = 'T'
                changed.append(i)
        elif base == 'G':
            if rng.random() < three_prime[length - 1 - i]:
                bases[i] = 'A'
                changed.append(i)
    return ''.join(bases), changed


def art_amplicon(fragment, adapter1, adapter2, length, rng):
    """adptSim -artp layout with seeded filler (adptSim's filler is unseeded).

    ART -amp -p reads mate 1 from the start and mate 2 from the reverse
    complement of the end, so mate 1 is fragment + adapter1 + random bases and
    mate 2 is revcomp(fragment) + adapter2 + random bases, each cut to `length`.
    """
    filler = lambda: ''.join(rng.choice('ACGT') for _ in range(length))
    mate1 = (fragment + adapter1 + filler())[:length]
    mate2 = (fragment.translate(COMPLEMENT)[::-1] + adapter2 + filler())[:length]
    return mate1 + mate2.translate(COMPLEMENT)[::-1]


def truncated_lognormal_mean(loc, scale, low, high):
    """Mean of a log-normal(loc, scale) truncated to [low, high]."""
    cdf = lambda x: 0.5 * (1 + erf(x / sqrt(2)))
    a, b = (log(low) - loc) / scale, (log(high) - loc) / scale
    return exp(loc + scale ** 2 / 2) * (cdf(b - scale) - cdf(a - scale)) / (cdf(b) - cdf(a))


def stage_seed(seed, depth, stage):
    digest = hashlib.sha256(f'{seed}:{depth}:{stage}'.encode()).digest()
    return int.from_bytes(digest[:4], 'big') % 2 ** 31


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def fasta_records(path):
    name, parts = None, []
    with open(path, encoding='ascii') as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:], []
            elif line:
                parts.append(line)
    if name is not None:
        yield name, ''.join(parts)


def fastq_records(path):
    with open(path, encoding='ascii') as handle:
        while header := handle.readline():
            sequence, _, quality = (handle.readline().rstrip('\n') for _ in range(3))
            yield header.rstrip('\n')[1:], sequence, quality


def run(tools, command, cwd, log_path, stdout=subprocess.DEVNULL):
    """Run a tool named by command[0]; return the command line as recorded."""
    with open(log_path, 'w') as log_handle:
        subprocess.run([tools[command[0]], *map(str, command[1:])], cwd=cwd, check=True,
                       stdout=stdout, stderr=log_handle)
    return ' '.join(map(str, command))


def tool_versions(tools):
    versions = {}
    gargammel = sorted(Path(tools['fragSim']).resolve().parent.parent.glob('conda-meta/gargammel-*.json'))
    versions['gargammel'] = json.loads(gargammel[-1].read_text())['version'] if gargammel else 'unknown'
    art = subprocess.run([tools['art_illumina']], capture_output=True, text=True).stdout
    versions['art_illumina'] = next((line.strip() for line in art.splitlines() if 'Version' in line), 'unknown')
    for name in ('AdapterRemoval', 'samtools'):
        output = subprocess.run([tools[name], '--version'], capture_output=True, text=True)
        versions[name] = (output.stdout or output.stderr).splitlines()[0].strip()
    versions['sha256'] = {name: file_sha256(Path(path).resolve()) for name, path in sorted(tools.items())}
    return versions


def simulate_depth(region, outdir, seed, depth, damages, config, tools):
    """Fragments and ART errors are shared by the damage arms of one depth.

    Intermediates go to the system temp directory (ART on a Windows drive
    under WSL took about 6 min per 5x arm, against seconds on Linux storage);
    only the files in FINAL are copied to `outdir`.
    """
    fragments, adapters = config['fragments'], config['adapters']
    mean = truncated_lognormal_mean(fragments['loc'], fragments['scale'], fragments['min'], fragments['max'])
    region_length = sum(len(sequence) for _, sequence in fasta_records(region))
    count = round(depth * region_length / mean)
    seeds = {stage: stage_seed(seed, depth, stage) for stage in ('fragments', 'damage', 'adapters', 'art')}
    scale = config['damage']['levels']
    results, commands = {}, []
    outdir.mkdir(parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with open(work / 'fragments.fa', 'w') as handle:
            commands.append(run(tools, ['fragSim', '-n', count, '--loc', fragments['loc'], '--scale',
                                        fragments['scale'], '-m', fragments['min'], '-M', fragments['max'],
                                        '--seed', seeds['fragments'], region.name],
                                region.parent, outdir / 'fragSim.log', stdout=handle))
        for level in damages:
            five = [min(1.0, value * scale[level]) for value in config['damage']['five_prime_ct']]
            three = [min(1.0, value * scale[level]) for value in config['damage']['three_prime_ga']]
            scratch = work / level
            scratch.mkdir()
            write_profile(scratch / 'profile', five, three)
            rng, filler = random.Random(seeds['damage']), random.Random(seeds['adapters'])
            truth = {}
            with open(scratch / 'amplicons.fa', 'w', newline='\n') as handle:
                for index, (name, sequence) in enumerate(fasta_records(work / 'fragments.fa')):
                    contig, strand, start, stop, _ = name.rsplit(':', 4)
                    damaged, changed = damage_sequence(sequence.upper(), five, three, rng)
                    key = f'f{index}'
                    truth[key] = (contig, strand, int(start), int(stop), len(sequence), changed)
                    amplicon = art_amplicon(damaged, adapters['forward'], adapters['reverse'],
                                            config['read_length'], filler)
                    handle.write(f'>{key}\n{amplicon}\n')
            for command, log in (
                    (['art_illumina', '-amp', '-p', '-na', '-ss', config['art_profile'], '-l',
                      config['read_length'], '-c', 1, '-rs', seeds['art'], '-i', 'amplicons.fa', '-o', 'art_'],
                     'art.log'),
                    (['AdapterRemoval', '--file1', 'art_1.fq', '--file2', 'art_2.fq', '--basename', 'ar',
                      '--adapter1', adapters['forward'], '--adapter2', adapters['reverse'],
                      '--collapse-deterministic', '--minlength', fragments['min'], '--minalignmentlength', 11,
                      '--threads', 1], 'AdapterRemoval.log')):
                line = run(tools, command, scratch, scratch / log)
                if line not in commands:
                    commands.append(line)
            results[level] = publish_reads(scratch, seed, depth, truth, region_length)
            (outdir / level).mkdir()
            for name in FINAL:
                shutil.copyfile(scratch / name, outdir / level / name)
    return dict(seeds=seeds, fragments=count, expected_fragment_mean=round(mean, 4), commands=commands,
                sets=results)


def publish_reads(out, seed, depth, truth, region_length):
    """Rename merged reads, write truth and a deterministic gzip, return stats."""
    if os.path.getsize(out / 'ar.collapsed.truncated'):
        raise ValueError('quality trimming is off, so no merged read should be truncated')
    reads = bases = 0
    fastq = out / 'reads.fastq'
    with open(fastq, 'w', newline='\n') as handle, open(out / 'truth.tsv', 'w', newline='\n') as table:
        table.write('read\tcontig\tstrand\tstart\tstop\tfragment_length\tread_length\tdamaged_positions\n')
        for name, sequence, quality in fastq_records(out / 'ar.collapsed'):
            if not name.startswith('M_'):
                raise ValueError(f'unexpected merged read name {name}')
            fragment = name[2:].split('-')[0]
            contig, strand, start, stop, length, changed = truth[fragment]
            read = f'm1_s{seed}_d{depth}_{fragment}'
            handle.write(f'@{read}\n{sequence}\n+\n{quality}\n')
            table.write(f'{read}\t{contig}\t{strand}\t{start}\t{stop}\t{length}\t{len(sequence)}\t'
                        f'{",".join(map(str, changed))}\n')
            reads, bases = reads + 1, bases + len(sequence)
    with open(fastq, 'rb') as source, open(out / 'reads.fastq.gz', 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as target:
            shutil.copyfileobj(source, target)
    stats = dict(merged_reads=reads, merged_bases=bases, achieved_depth=round(bases / region_length, 4),
                 merge_yield=round(reads / len(truth), 6),
                 sha256={name: file_sha256(out / name) for name in
                         ('reads.fastq', 'reads.fastq.gz', 'truth.tsv', 'profile5p.prof', 'profile3p.prof')})
    fastq.unlink()
    return stats


def generate(args):
    config = json.loads(args.config.read_text())
    benchmark = json.loads(args.benchmark.read_text())
    records = list(fasta_records(args.region))
    if len(records) != 1 or sequence_sha256(records[0][1].upper()) != benchmark['region']['sequence_sha256']:
        raise SystemExit('region FASTA does not match the pinned M1 region SHA256')
    tools = {name: shutil.which(name, path=str(args.gargammel_bin)) for name in TOOLS}
    tools['AdapterRemoval'] = shutil.which(str(args.adapterremoval))
    missing = sorted(name for name, path in tools.items() if path is None)
    if missing:
        raise SystemExit(f'missing tools: {", ".join(missing)}')
    seeds = args.seeds or config['seeds']
    depths = args.depths or config['depths']
    damages = args.damage or list(config['damage']['levels'])
    staging = Path(tempfile.mkdtemp(prefix=args.output_dir.name + '.', suffix='.tmp', dir=args.output_dir.parent))
    try:
        region = staging / 'region.fa'
        shutil.copyfile(args.region, region)
        subprocess.run([tools['samtools'], 'faidx', 'region.fa'], cwd=staging, check=True)
        canonical = json.dumps(config, sort_keys=True, separators=(',', ':')).encode()
        source = Path(__file__).read_bytes().replace(b'\r\n', b'\n')
        manifest = dict(config=config, config_sha256=hashlib.sha256(canonical).hexdigest(),
                        generator_sha256=hashlib.sha256(source).hexdigest(),
                        region_sha256=benchmark['region']['sequence_sha256'],
                        tools=tool_versions(tools), seeds=seeds, depths=depths, damage=damages, runs={})
        for seed in seeds:
            for depth in depths:
                manifest['runs'][f'seed{seed}/{depth}x'] = simulate_depth(
                    region, staging / f'seed{seed}' / f'{depth}x', seed, depth, damages, config, tools)
        (staging / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n', newline='\n')
        os.replace(staging, args.output_dir)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description='M1 read simulation (see module docstring).')
    commands = parser.add_subparsers(dest='command', required=True)
    profile = commands.add_parser('profile', help='derive a damage profile from mapDamage misincorporation.txt')
    profile.add_argument('misincorporation', type=Path)
    reads = commands.add_parser('generate', help='simulate merged read sets into a new directory')
    reads.add_argument('region', type=Path, help='M1 region FASTA from m1_region.py')
    reads.add_argument('-o', '--output-dir', type=Path, required=True)
    reads.add_argument('--gargammel-bin', type=Path, required=True,
                       help='directory with fragSim, art_illumina and samtools')
    reads.add_argument('--adapterremoval', type=Path, required=True)
    reads.add_argument('--seeds', type=int, nargs='+', help='default: the pinned seeds')
    reads.add_argument('--depths', type=int, nargs='+', help='default: the pinned depths')
    reads.add_argument('--damage', nargs='+', choices=('none', 'moderate', 'heavy'), help='default: all')
    reads.add_argument('--config', type=Path, default=CONFIG)
    reads.add_argument('--benchmark', type=Path, default=BENCHMARK)
    args = parser.parse_args(argv)
    if args.command == 'profile':
        print(json.dumps(profile_from_misincorporation(args.misincorporation)))
        return
    if args.output_dir.exists():
        parser.error(f'output exists: {args.output_dir}')
    generate(args)


if __name__ == '__main__':
    main()
