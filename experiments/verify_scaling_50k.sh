#!/usr/bin/env bash
# User-run actual-data parity check; run from the repository root.
set -euo pipefail
input=results/damage-string-graph-emn001-smoke-50000-v1/reads-50000.fq.gz
profile=results/raw-consensus-100k/profile
baseline=results/damage-string-graph-emn001-output-contract-50000-v1
out=results/damage-string-graph-emn001-scaling-50000-v1
for file in "$input" "${profile}5p.prof" "${profile}3p.prof"; do
    test -f "$file"
done
for file in before.fasta consensus.fasta assembled.fasta unresolved.fasta placements.tsv consensus.tsv; do
    test -f "$baseline/$file"
done
mkdir "$out"
sha256sum src/anvaya/damage_string_graph.py src/anvaya/phase_graph.py \
    "$input" "${profile}5p.prof" "${profile}3p.prof" > "$out/input-source.sha256"
timeout 120 /usr/bin/time -v -o "$out/time.txt" \
    env PYTHONPATH=src python3 -m anvaya damage-assemble \
    --input "$input" --profile-prefix "$profile" --max-reads 50000 \
    --output-before "$out/before.fasta" \
    --output-consensus "$out/consensus.fasta" \
    --output-assembled "$out/assembled.fasta" \
    --output-unresolved "$out/unresolved.fasta" \
    --diagnostics "$out/diagnostics.json" \
    --placements-report "$out/placements.tsv" \
    --consensus-report "$out/consensus.tsv" \
    > "$out/stdout.txt" 2> "$out/stderr.txt"
for file in before.fasta consensus.fasta assembled.fasta unresolved.fasta placements.tsv consensus.tsv; do
    cmp "$baseline/$file" "$out/$file"
done
printf 'PASS: all four FASTA files and both evidence reports match the baseline.\n'
cat "$out/time.txt"
