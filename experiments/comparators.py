"""Run one frozen comparator arm from comparators.json (#87).

    python experiments/comparators.py run megahit --reads R -o OUT
    python experiments/comparators.py run bcftools-damage --reads R \
        --contigs OUT/contigs.fasta --profile PREFIX -o OUT2

OUT must not exist. It gets contigs.fasta, manifest.json (written last),
commands.log and the intermediates in work/. Comparators only: Anvaya's own
assembly never calls these tools.
"""

import argparse
from array import array
import hashlib
import json
from math import log10
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

from anvaya.raw_consensus import DamageProfile
from m1_reads import file_sha256

CONFIG = Path(__file__).with_name('comparators.json')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def rescale_qualities(sequence, qualities, reverse, profile):
    """Lower the quality of bases that damage could have produced.

    `sequence` and `qualities` are in SAM (reference) orientation. A sequenced T
    at 0-based distance i from the molecule's 5' end is damage with probability
    d / (1 + d), d being the C>T rate at i and C and T being equally likely
    beforehand; an A likewise with the G>A rate at its distance from the 3' end.
    """
    molecule = sequence.translate(COMPLEMENT)[::-1] if reverse else sequence
    length = len(sequence)
    output = list(qualities)
    for position, base in enumerate(molecule):
        rates, distance = {'T': (profile.five_prime_ct, position),
                           'A': (profile.three_prime_ga, length - 1 - position)}.get(base, ((), 0))
        rate = rates[distance] if distance < len(rates) else 0
        if rate:
            index = length - 1 - position if reverse else position
            correct = (1 - 10 ** (-qualities[index] / 10)) / (1 + rate)
            output[index] = min(qualities[index], int(-10 * log10(1 - correct)))
    return output


def rescale_bam(source, prefix, target):
    import pysam
    profile = DamageProfile.from_prefix(prefix)
    with pysam.AlignmentFile(source) as reads, pysam.AlignmentFile(target, 'wb', template=reads) as out:
        for read in reads:
            if not read.is_unmapped:
                read.query_qualities = array('B', rescale_qualities(
                    read.query_sequence, read.query_qualities, read.is_reverse, profile))
            out.write(read)


def check_tools(arm, environment):
    """Stop unless every tool is the pinned one; return what was checked."""
    found = {}
    for command, expected in arm['versions'].items():
        result = subprocess.run(command, shell=True, env=environment, capture_output=True, text=True)
        if f' {expected} ' not in f" {' '.join((result.stdout + result.stderr).split())} ":
            raise SystemExit(f'{command}: expected {expected!r}')
        found[command] = expected
    for name, expected in arm.get('sha256', {}).items():
        path = shutil.which(name, path=environment['PATH'])
        if path is None or file_sha256(Path(path).resolve()) != expected:
            raise SystemExit(f'{name}: missing or not the pinned binary {expected}')
        found[name] = expected
    return found


def run_arm(name, inputs, output, config_path=CONFIG, environments=Path(sys.prefix).parent):
    config = json.loads(config_path.read_text())
    arm = config['arms'][name]
    if output.exists():
        raise SystemExit(f'output exists: {output}')
    if set(arm['inputs']) != set(inputs):
        raise SystemExit(f'{name} needs exactly: {", ".join(arm["inputs"])}')
    files = {key: [path] if key != 'profile' else [Path(f'{path}{end}.prof') for end in ('5p', '3p')]
             for key, path in inputs.items()}
    for path in (path for paths in files.values() for path in paths):
        if not path.is_file():
            raise SystemExit(f'no such file: {path}')
    root = Path(__file__).resolve().parents[1]
    paths = [str(environments / env / 'bin') for env in arm['environments']]
    environment = dict(os.environ, PATH=os.pathsep.join([*paths, '/usr/bin', '/bin']), LC_ALL='C',
                       PYTHONPATH=os.pathsep.join([str(root / 'src'), str(root / 'experiments')]))
    tools = check_tools(arm, environment)
    work = output.resolve() / 'work'
    work.mkdir(parents=True)
    fasta = output.resolve() / 'contigs.fasta'
    values = {key: shlex.quote(str(value)) for key, value in dict(
        {key: path.resolve() for key, path in inputs.items()}, work=work, fasta=fasta,
        python=sys.executable, script=Path(__file__).resolve()).items()}
    with (output / 'commands.log').open('w') as log:
        for template in arm['commands']:
            command = template.format(threads=config['threads'], **values)
            print(f'$ {command}', file=log, flush=True)
            if subprocess.run(['bash', '-o', 'pipefail', '-c', command], env=environment,
                              stdout=log, stderr=log).returncode:
                raise SystemExit(f'{name} failed; see {output / "commands.log"}')
    manifest = dict(arm=name, config=arm, threads=config['threads'], tools=tools,
                    config_sha256=hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
                    inputs={key: [file_sha256(path) for path in paths] for key, paths in files.items()},
                    contigs_sha256=file_sha256(fasta))
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')


def main(argv=None):
    parser = argparse.ArgumentParser(description='Run one frozen comparator arm (see module docstring).')
    commands = parser.add_subparsers(dest='command', required=True)
    run = commands.add_parser('run', help='run one arm into a new directory')
    run.add_argument('arm', choices=list(json.loads(CONFIG.read_text())['arms']))
    run.add_argument('--reads', type=Path, required=True, help='merged reads, FASTQ, optionally gzipped')
    run.add_argument('--contigs', type=Path, help='contigs.fasta of the megahit arm (consensus arms)')
    run.add_argument('--profile', type=Path, help='damage profile prefix; {prefix}5p.prof and {prefix}3p.prof')
    run.add_argument('-o', '--output-dir', type=Path, required=True)
    run.add_argument('--environments', type=Path, default=Path(sys.prefix).parent,
                     help='directory holding the conda environments (default: next to the running one)')
    rescale = commands.add_parser('rescale', help='rescale BAM base qualities for damage')
    rescale.add_argument('source')
    rescale.add_argument('prefix')
    rescale.add_argument('target')
    args = parser.parse_args(argv)
    if args.command == 'rescale':
        rescale_bam(args.source, args.prefix, args.target)
        return
    inputs = {key: getattr(args, key) for key in ('reads', 'contigs', 'profile') if getattr(args, key) is not None}
    run_arm(args.arm, inputs, args.output_dir, environments=args.environments)


if __name__ == '__main__':
    main()
