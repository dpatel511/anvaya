#!/usr/bin/env bash
# User-run full pilot; the agent verifies syntax and generated inputs only.
set -euo pipefail
cd "$(dirname "$0")/.."

python_bin=/root/miniforge3/bin/python3
quast_bin=/root/miniforge3/envs/quast/bin/quast.py
reference=data/single-species/NC_000964.3.fasta
pilot=results/bsub168-5x-pilot-v1/input

test -x "$python_bin"
test -x "$quast_bin"
test -f "$reference"
for condition in clean damaged; do
    test -f "$pilot/$condition/reads.fq.gz"
    test -f "$pilot/$condition/profile5p.prof"
    test -f "$pilot/$condition/profile3p.prof"
    if test -e "results/bsub168-5x-joint-frontier-$condition-v1"; then
        printf 'Refusing existing output: %s\n' "results/bsub168-5x-joint-frontier-$condition-v1" >&2
        exit 1
    fi
done

for condition in clean damaged; do
    "$python_bin" experiments/matched_fastq_benchmark.py \
        --input "$pilot/$condition/reads.fq.gz" \
        --profile-prefix "$pilot/$condition/profile" \
        --output "results/bsub168-5x-joint-frontier-$condition-v1" \
        --max-reads 270348 --arms supported_joins joint_frontier \
        --reference "$reference" --metaquast "$quast_bin"
done
