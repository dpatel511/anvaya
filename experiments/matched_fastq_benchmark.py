"""User-run matched FASTQ evaluation; failed candidates remain research-only.

Linux/WSL runner. Assembly receives no reference. Raw offsets are 0-based and
intervals half-open. Each input record is one molecule: merged/single fragments
only; paired libraries require a separately verified preprocessing manifest.
"""

import argparse
import csv
from dataclasses import asdict
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

from anvaya.carpedeam_backend import _fasta_lengths, _sha256_file, scan_sequence_input
from anvaya.exact_string_graph import assemble_exact_unitigs, evidence_pool
from anvaya.output import write_named_fasta
from anvaya.raw_consensus import DamageProfile, project_raw_consensus
from anvaya.reads import load_reads
from phase_constrained_paths import extract
from phase_first_templates import normalize
from quality_pre_layout import SETTINGS as QUALITY_SETTINGS, correct
from supported_unitig_joins import SETTINGS as JOIN_SETTINGS, join
from joint_frontier_consensus import SETTINGS as FRONTIER_SETTINGS, extend as joint_extend

ROOT = Path(__file__).resolve().parents[1]


def length_metrics(lengths):
    total = sum(lengths)
    cumulative = n50 = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= (total + 1) // 2:
            n50 = length
            break
    return dict(contigs=len(lengths), bases=total, n50=n50,
        aun=sum(n * n for n in lengths) / total if total else 0,
        longest=max(lengths, default=0),
        bases_ge500=sum(n for n in lengths if n >= 500),
        bases_ge1000=sum(n for n in lengths if n >= 1000))


def fasta_metrics(path):
    return length_metrics(_fasta_lengths(path) if path.stat().st_size else [])


def validate_nested_cohort(reads, previous):
    """A depth comparison must preserve IDs, sequences and original qualities."""
    lookup = {read.name.split()[0]: read for read in reads}
    old_ids = [read.name.split()[0] for read in previous]
    if len(set(old_ids)) != len(previous) or len(lookup) != len(reads):
        raise ValueError('nested cohorts require unique identifiers')
    if len(previous) >= len(reads):
        raise ValueError('nested cohort must add reads')
    for old, name in zip(previous, old_ids):
        new = lookup.get(name)
        if new is None or (new.sequence, new.qualities) != (old.sequence, old.qualities):
            raise ValueError(f'nested cohort changed or omitted read: {name}')
    return dict(previous_reads=len(previous), retained_previous_reads=len(previous),
                added_reads=len(reads) - len(previous))


def worker(args):
    reads = load_reads(args.input, maximum_reads=args.max_reads)
    if any(r.qualities is None for r in reads):
        raise ValueError('FASTQ qualities are required')
    if len({r.name.split()[0] for r in reads}) != len(reads):
        raise ValueError('duplicate read identifiers; molecule identity is unresolved')
    profile = DamageProfile.from_prefix(args.profile_prefix)
    diagnostics = {}
    if args.worker == 'constrained':
        print(f'normalizing_reads={len(reads)}', flush=True)
        conflicts = set()
        normalized, diagnostics['normalization'] = normalize(
            reads, profile, incompatible_pairs=conflicts)
        graph = assemble_exact_unitigs(normalized)
        graph, diagnostics['extraction'] = extract(graph, conflicts, list(range(len(reads))))
    elif args.worker in ('quality_exact', 'supported_joins', 'joint_frontier'):
        corrected, diagnostics['quality_pre_layout'] = correct(reads, profile)
        graph = assemble_exact_unitigs(corrected)
    else:
        graph = assemble_exact_unitigs(reads)
    print(f'layout_contigs={len(graph.unitigs)}', flush=True)
    pool, diagnostics['placements'] = evidence_pool(reads, graph)
    if args.worker in ('supported_joins', 'joint_frontier'):
        pool, diagnostics['unitig_joins'] = join(pool, profile)
        if 'placements' in diagnostics['unitig_joins']:
            diagnostics['placements'] = diagnostics['unitig_joins']['placements']
    if args.worker == 'joint_frontier':
        pool, diagnostics['joint_frontier'] = joint_extend(pool, profile)
        if 'placements' in diagnostics['joint_frontier']:
            diagnostics['placements'] = diagnostics['joint_frontier']['placements']
    if diagnostics['placements']['missing_raw_reads']:
        raise ValueError('graph extraction lost raw placements')
    out = args.output
    with (out / 'decisions.tsv').open('w') as decisions, (out / 'placements.tsv').open('w') as placements:
        polished, consensus = project_raw_consensus(pool, profile,
            report=decisions, placements_report=placements)
    diagnostics['consensus'] = asdict(consensus)
    partitions = {'before': [], 'consensus': [], 'assembled': [], 'unresolved': []}
    with (out / 'provenance.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['contig', 'raw_index', 'read', 'molecule', 'offset_0based', 'reverse',
                         'read_start_0based', 'read_stop_exclusive'])
        for i, (record, read, provenance) in enumerate(zip(
                pool.derived, polished, pool.provenance_placements, strict=True), 1):
            name = f'unitig_{i}'
            for p in provenance:
                writer.writerow([name, p.read_index, reads[p.read_index].name,
                    pool.records[p.read_index].molecule_id, p.offset, int(p.reverse),
                    p.read_start, p.read_stop])
            if len(read.sequence) < args.min_length:
                continue
            partitions['before'].append((name, record.current.sequence))
            partitions['consensus'].append((name, read.sequence))
            molecules = {pool.records[p.read_index].molecule_id for p in record.raw_placements}
            destination = 'assembled' if len(molecules) >= 2 else 'unresolved'
            partitions[destination].append((name, read.sequence))
    for name, records in partitions.items():
        write_named_fasta(records, out / f'{name}.fasta')
    (out / 'diagnostics.json').write_text(json.dumps(diagnostics, indent=2) + '\n')


def execute(command, out, timeout, memory_mib):
    """Bound the entire process group and preserve failures and timing logs."""
    out.mkdir()
    timed = ['/usr/bin/time', '-v', '-o', str(out / 'time.txt'), *map(str, command)]
    def limits():
        resource.setrlimit(resource.RLIMIT_AS, (memory_mib * 1024**2,) * 2)
    started = time.perf_counter()
    environment = dict(os.environ, PYTHONPATH=os.pathsep.join((str(ROOT / 'src'), str(ROOT / 'experiments'))))
    with (out / 'stdout.txt').open('w') as stdout, (out / 'stderr.txt').open('w') as stderr:
        process = subprocess.Popen(timed, cwd=ROOT, env=environment, stdout=stdout, stderr=stderr,
                                   start_new_session=True, preexec_fn=limits)
        timed_out = False
        try:
            process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
        except KeyboardInterrupt:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            raise
    result = dict(command=list(map(str, command)), returncode=process.returncode,
                  status='timeout' if timed_out else 'completed' if process.returncode == 0 else 'failed',
                  elapsed_seconds=time.perf_counter() - started)
    (out / 'run.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--profile-prefix', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--max-reads', type=int, default=1000)
    p.add_argument('--nested-input', type=Path, help='smaller cohort that must be retained unchanged')
    p.add_argument('--min-length', type=int, default=31)
    p.add_argument('--timeout-seconds', type=int, default=1800)
    p.add_argument('--memory-mib', type=int, default=8192)
    p.add_argument('--carpedeam', type=Path)
    p.add_argument('--arms', nargs='+', choices=('production', 'raw_exact', 'quality_exact', 'supported_joins', 'joint_frontier', 'constrained', 'carpedeam'),
                   default=('production', 'raw_exact', 'constrained', 'carpedeam'))
    p.add_argument('--reference', type=Path)
    p.add_argument('--metaquast', type=Path)
    p.add_argument('--worker', choices=('raw_exact', 'quality_exact', 'supported_joins', 'joint_frontier', 'constrained'), help=argparse.SUPPRESS)
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if min(args.max_reads, args.min_length, args.timeout_seconds, args.memory_mib) < 1:
        raise ValueError('counts and resource limits must be positive')
    if len(set(args.arms)) != len(args.arms):
        raise ValueError('benchmark arms must be distinct')
    for name in ('input', 'profile_prefix', 'output', 'carpedeam', 'reference', 'metaquast', 'nested_input'):
        value = getattr(args, name)
        if value is not None:
            setattr(args, name, value.resolve())
    if args.worker:
        worker(args)
        return 0
    if bool(args.reference) != bool(args.metaquast):
        raise ValueError('reference and metaquast must be supplied together')
    if args.output.exists():
        raise ValueError(f'refusing to reuse output directory: {args.output}')
    profiles = [Path(f'{args.profile_prefix}{end}.prof') for end in ('5p', '3p')]
    DamageProfile.from_prefix(args.profile_prefix)
    for path in (args.input, *profiles, args.carpedeam, args.reference, args.metaquast, args.nested_input):
        if path is not None and not path.is_file():
            raise ValueError(f'missing input/tool: {path}')
    scan = scan_sequence_input(args.input)
    if scan.format != 'FASTQ' or scan.reads > args.max_reads:
        raise ValueError('provide an exact bounded FASTQ cohort; no silent truncation')
    reads = load_reads(args.input, maximum_reads=args.max_reads)
    if len({r.name.split()[0] for r in reads}) != len(reads):
        raise ValueError('duplicate read identifiers; resolve molecule identity first')
    if any(r.qualities is None for r in reads):
        raise ValueError('FASTQ qualities required')
    nested = None
    if args.nested_input:
        previous = load_reads(args.nested_input, maximum_reads=args.max_reads)
        nested = validate_nested_cohort(reads, previous)
        del previous
    args.output.mkdir(parents=True)
    paths = [args.input, *profiles, Path(sys.executable), *sorted((ROOT / 'src/anvaya').glob('*.py')),
        *[ROOT / 'experiments' / name for name in ('matched_fastq_benchmark.py',
          'phase_first_templates.py', 'phase_constrained_paths.py', 'quality_pre_layout.py',
          'supported_unitig_joins.py', 'joint_frontier_consensus.py')]]
    paths += [p for p in (args.carpedeam, args.reference, args.metaquast, args.nested_input) if p]
    manifest = dict(input=str(args.input), input_scan=asdict(scan), python_version=sys.version, settings={
        k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
        source_input_tool_sha256={str(p): _sha256_file(p) for p in paths},
        revision=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        research_candidate=('known synthetic coordinate failures; not approved for production'
                            if 'constrained' in args.arms else 'constrained candidate not run'),
        quality_pre_layout_candidate=(dict(status='failed frozen synthetic promotion gate; isolated evaluation only',
                                          settings=QUALITY_SETTINGS)
                                      if {'quality_exact', 'supported_joins', 'joint_frontier'} & set(args.arms) else None),
        supported_unitig_join_candidate=(dict(status='incremental synthetic gate passed; inherited promotion failures; research only',
                                             settings=JOIN_SETTINGS)
                                        if {'supported_joins', 'joint_frontier'} & set(args.arms) else None),
        joint_frontier_candidate=(dict(status='2026-10-12 incremental development gate passed; inherited promotion failures; research only',
                                      settings=FRONTIER_SETTINGS)
                                 if 'joint_frontier' in args.arms else None),
        memory_limit_policy='inherited per-process virtual address-space limit; not aggregate RSS',
        molecule_policy='one unique FASTQ identifier per merged/single fragment', nested_cohort=nested,
        accuracy_status='pending reference evaluation' if args.reference else 'not evaluated',
        limitations=['source cohort is fixed, not a random population replicate',
          'unique record IDs are molecule proxies; PCR independence is not established',
          'CarpeDeam has no comparable raw-placement support partition',
          'reference mapping is an evaluation proxy, not read-origin truth'])
    (args.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    write_named_fasta([(f'read_{i}', r.sequence) for i, r in enumerate(reads)], args.output / 'input.fasta')
    summary = {'input': {'all': length_metrics([len(r.sequence) for r in reads])}}
    del reads
    runs = {}
    for mode in args.arms:
        out = args.output / mode
        if mode == 'production':
            cmd = [sys.executable, '-m', 'anvaya', 'damage-assemble', '--input', args.input,
                '--profile-prefix', args.profile_prefix, '--max-reads', args.max_reads,
                '--min-output-length', args.min_length]
            for flag, filename in [('output-before', 'before.fasta'), ('output-consensus', 'consensus.fasta'),
                ('output-assembled', 'assembled.fasta'), ('output-unresolved', 'unresolved.fasta'),
                ('diagnostics', 'diagnostics.json'), ('placements-report', 'placements.tsv'),
                ('consensus-report', 'decisions.tsv')]:
                cmd += [f'--{flag}', out / filename]
        elif mode == 'carpedeam':
            if args.carpedeam is None:
                runs[mode] = {'status': 'skipped', 'reason': 'no executable supplied'}
                continue
            cmd = [sys.executable, '-m', 'anvaya', 'carpedeam-assemble', '--input', args.input,
                '--profile-prefix', args.profile_prefix, '--output', out / 'consensus.fasta',
                '--temporary-directory', out / 'tmp', '--diagnostics', out / 'diagnostics.json',
                '--executable', args.carpedeam, '--min-contig-length', args.min_length, '--threads', 2]
        else:
            cmd = [sys.executable, Path(__file__).resolve(), '--worker', mode, '--input', args.input,
                '--profile-prefix', args.profile_prefix, '--output', out,
                '--max-reads', args.max_reads, '--min-length', args.min_length]
        runs[mode] = execute(cmd, out, args.timeout_seconds, args.memory_mib)
        if runs[mode]['status'] == 'completed':
            try:
                summary[mode] = {'all': fasta_metrics(out / 'consensus.fasta')}
                if mode != 'carpedeam':
                    summary[mode]['supported'] = fasta_metrics(out / 'assembled.fasta')
                    summary[mode]['unresolved'] = fasta_metrics(out / 'unresolved.fasta')
                    if summary[mode]['all']['bases'] != (summary[mode]['supported']['bases'] +
                                                       summary[mode]['unresolved']['bases']):
                        raise ValueError('output partition base counts disagree')
                    summary[mode]['unresolved_contig_fraction'] = (
                        summary[mode]['unresolved']['contigs'] / summary[mode]['all']['contigs']
                        if summary[mode]['all']['contigs'] else 0)
                summary[mode]['output_to_input_base_ratio'] = summary[mode]['all']['bases'] / scan.bases
            except (OSError, ValueError) as exc:
                runs[mode].update(status='invalid_output', error=str(exc))
                summary.pop(mode, None)
        print(f"{mode}: {runs[mode]['status']}", flush=True)
        (args.output / 'summary.json').write_text(json.dumps(dict(metrics=summary, runs=runs), indent=2) + '\n')
    if args.reference:
        fastas = [args.output / 'input.fasta'] + [args.output / mode / 'consensus.fasta'
            for mode in summary if mode != 'input' and summary[mode]['all']['contigs']]
        labels = ['input'] + [mode for mode in summary
            if mode != 'input' and summary[mode]['all']['contigs']]
        cmd = [args.metaquast, *fastas, '--labels', ','.join(labels), '-r', args.reference, '--min-contig', args.min_length,
               '--min-identity', 90, '--threads', 2, '-o', args.output / 'metaquast-results']
        runs['reference_evaluation'] = execute(cmd, args.output / 'evaluation',
                                             args.timeout_seconds, args.memory_mib)
        manifest['accuracy_status'] = ('reference mapping proxy reports available'
            if runs['reference_evaluation']['status'] == 'completed' else 'reference evaluation failed')
        (args.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    (args.output / 'summary.json').write_text(json.dumps(dict(metrics=summary, runs=runs), indent=2) + '\n')
    with (args.output / 'metrics.tsv').open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        fields = tuple(length_metrics([]))
        writer.writerow(['arm', 'output_set', *fields])
        for arm, sets in summary.items():
            for name in ('all', 'supported', 'unresolved'):
                if name in sets:
                    writer.writerow([arm, name, *(sets[name][field] for field in fields)])
    return int(any(r['status'] not in ('completed', 'skipped') for r in runs.values()))


if __name__ == '__main__':
    sys.exit(main())
