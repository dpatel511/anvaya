"""User-run merged-fragment damage counts; no assembly or profile promotion.

SAM positions are 1-based on disk; pysam reference intervals are 0-based,
half-open. mapDamage Pos=1 is physical end distance zero. Mapping references
are proxies and never select an assembly input. Original FASTQs stay unchanged.
"""

import argparse
from collections import Counter
import csv
import gzip
from importlib.metadata import version
import json
from pathlib import Path
import subprocess

from paired_input_preflight import checksum, pairs, records


def summarize_counts(path):
    counts = Counter()
    by_reference = Counter()
    with path.open() as handle:
        rows = csv.DictReader((line for line in handle if not line.startswith('#')), delimiter='\t')
        for row in rows:
            end, position = row['End'], int(row['Pos'])
            if end not in ('5p', '3p') or position < 1:
                raise ValueError('invalid mapDamage end position')
            transition, base = ('C>T', 'C') if end == '5p' else ('G>A', 'G')
            denominator, numerator = int(row[base]), int(row[transition])
            if not 0 <= numerator <= denominator:
                raise ValueError('invalid mapDamage substitution count')
            counts[end, position, 'opportunities'] += denominator
            counts[end, position, 'changes'] += numerator
            if denominator:
                by_reference[row['Chr'], end, position, 'opportunities'] += denominator
                by_reference[row['Chr'], end, position, 'changes'] += numerator
    pooled = []
    for end, position in sorted({(key[0], key[1]) for key in counts}):
        n, k = counts[end, position, 'opportunities'], counts[end, position, 'changes']
        pooled.append(dict(end=end, distance_0based=position - 1, opportunities=n,
                           substitutions=k, observed_frequency=k / n if n else None))
    return dict(pooled=pooled, by_reference=[dict(reference=r, end=e, distance_0based=p - 1,
        opportunities=by_reference[r, e, p, 'opportunities'],
        substitutions=by_reference[r, e, p, 'changes'])
        for r, e, p in sorted({key[:3] for key in by_reference})],
        status='observed mismatch counts only; review before exporting damage probabilities')


def run(args):
    import pysam

    inputs = [args.left, args.right, args.reference]
    for path in inputs + [args.adapterremoval, args.bwa, args.samtools, args.mapdamage]:
        if not path.is_file():
            raise ValueError(f'missing input/tool: {path}')
    if args.output.exists():
        raise ValueError('refusing to reuse profiling output')
    args.output.mkdir(parents=True)
    out = args.output
    source_ids = set()
    for pair in pairs(args.left, args.right):
        if pair[0][0] in source_ids:
            raise ValueError('duplicate source pair ID')
        source_ids.add(pair[0][0])
    if not source_ids:
        raise ValueError('empty source pairs')
    manifest = dict(source_pairs=len(source_ids), pysam_version=pysam.__version__,
        mapdamage_version=version('mapdamage'), commands=[],
        sha256={str(p): checksum(p) for p in inputs + [args.adapterremoval, args.bwa,
            args.samtools, args.mapdamage, Path(__file__), Path(__file__).with_name('paired_input_preflight.py')]},
        limitations=['Merged molecules only; unmerged mates retained separately.',
            'Reference panel is a mapping proxy, not TAF016 origin truth.',
            'MAPQ>=30/full ungapped alignment selection biases the profile toward easy reads.',
            'Coordinate duplicate removal can also collapse distinct molecules.',
            'Mismatch frequencies include reference divergence and sequencing error.'])

    def execute(command):
        command = list(map(str, command))
        manifest['commands'].append(command)
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
        with (out / 'workflow.log').open('a') as log:
            completed = subprocess.run(command, stdout=log, stderr=log)
        if completed.returncode:
            tail = '\n'.join((out / 'workflow.log').read_text().splitlines()[-15:])
            raise RuntimeError(f'command failed ({completed.returncode}): {command}\n{tail}')

    execute([args.adapterremoval, '--file1', args.left, '--file2', args.right,
        '--basename', out / 'adapterremoval', '--collapse-deterministic',
        '--minlength', '1', '--minalignmentlength', '11', '--threads', '2', '--gzip'])
    merged_ids, length_counts = set(), Counter()
    with gzip.open(out / 'merged.fq.gz', 'wt') as handle:
        for name, mate, sequence, quality in records(out / 'adapterremoval.collapsed.gz'):
            # AdapterRemoval v2 labels merged records with exactly one M_
            # prefix. Remove that tool annotation, not part of the source ID.
            if not name.startswith('M_'):
                raise ValueError('unexpected AdapterRemoval merged ID convention')
            name = name[2:]
            if name not in source_ids or name in merged_ids:
                raise ValueError(f'merged molecule missing from source or repeated: {name!r}')
            merged_ids.add(name)
            length_counts[len(sequence)] += 1
            handle.write(f'@{name}\n{sequence}\n+\n{quality}\n')
    # No terminal quality/N trimming flags are enabled. Never silently include
    # truncated fragments whose physical ends may no longer be present.
    if any(records(out / 'adapterremoval.collapsed.truncated.gz')):
        raise ValueError('unexpected terminal-truncated merged fragments')
    manifest.update(merged_molecules=len(merged_ids), merged_length_counts=dict(length_counts),
                    merged_sha256=checksum(out / 'merged.fq.gz'))
    if not merged_ids:
        raise ValueError('no merged fragments; stop before mapping')
    execute([args.bwa, 'index', '-p', out / 'reference', args.reference])
    with (out / 'reads.sai').open('wb') as handle, (out / 'workflow.log').open('a') as log:
        command = list(map(str, [args.bwa, 'aln', '-l', '1024', '-n', '0.01', '-t', '2',
                                out / 'reference', out / 'merged.fq.gz']))
        manifest['commands'].append(command)
        subprocess.run(command, check=True, stdout=handle, stderr=log)
    with (out / 'reads.sam').open('w') as handle, (out / 'workflow.log').open('a') as log:
        command = list(map(str, [args.bwa, 'samse', out / 'reference', out / 'reads.sai', out / 'merged.fq.gz']))
        manifest['commands'].append(command)
        subprocess.run(command, check=True, stdout=handle, stderr=log)
    mapping = Counter()
    with pysam.AlignmentFile(out / 'reads.sam', 'r') as source:
        with pysam.AlignmentFile(out / 'eligible.bam', 'wb', header=source.header) as target:
            for read in source:
                if read.is_secondary or read.is_supplementary:
                    mapping['alternative_records'] += 1
                    continue
                mapping['primary_records'] += 1
                if read.is_unmapped:
                    mapping['unmapped'] += 1
                elif read.mapping_quality < 30:
                    mapping['low_mapq'] += 1
                elif not read.cigartuples or any(op not in (0, 7, 8) for op, size in read.cigartuples):
                    mapping['clipped_or_gapped'] += 1
                else:
                    mapping['eligible_before_duplicate_removal'] += 1
                    target.write(read)
    if mapping['primary_records'] != len(merged_ids):
        raise ValueError('mapping omitted or duplicated merged primary records')
    execute([args.samtools, 'sort', '-o', out / 'eligible.sorted.bam', out / 'eligible.bam'])
    execute([args.samtools, 'markdup', '-r', '-s', out / 'eligible.sorted.bam', out / 'profile.bam'])
    execute([args.samtools, 'index', out / 'profile.bam'])
    with pysam.AlignmentFile(out / 'profile.bam') as bam:
        mapping['eligible_after_duplicate_removal'] = sum(1 for _ in bam)
    manifest['mapping'] = dict(mapping)
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    if not mapping['eligible_after_duplicate_removal']:
        raise ValueError('no eligible mapped fragments; no zero profile generated')
    # Use a local reference copy so mapDamage creates no index beside the input.
    import shutil
    shutil.copyfile(args.reference, out / 'reference.fa')
    execute([args.samtools, 'faidx', out / 'reference.fa'])
    execute([args.mapdamage, '-i', out / 'profile.bam', '-r', out / 'reference.fa',
        '-d', out / 'mapdamage', '--no-stats', '-l', '20', '-m', '10', '-Q', '20'])
    summary = summarize_counts(out / 'mapdamage/misincorporation.txt')
    summary['mapping'] = dict(mapping)
    (out / 'counts.json').write_text(json.dumps(summary, indent=2) + '\n')
    manifest['output_sha256'] = {str(p.relative_to(out)): checksum(p) for p in
        [out / 'merged.fq.gz', out / 'profile.bam', out / 'counts.json',
         out / 'mapdamage/misincorporation.txt', *sorted(out.glob('adapterremoval*'))] if p.is_file()}
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps(dict(source_pairs=len(source_ids), merged_molecules=len(merged_ids),
                         mapping=dict(mapping), status=summary['status']), indent=2))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('left', 'right', 'reference', 'output', 'adapterremoval', 'bwa', 'samtools', 'mapdamage'):
        parser.add_argument('--' + name, required=True, type=Path)
    run(parser.parse_args(argv))


if __name__ == '__main__':
    main()
