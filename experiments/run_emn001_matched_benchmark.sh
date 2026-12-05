#!/usr/bin/env bash
# User-run datasets only. Use an unused output directory; no silent cohort slicing.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash experiments/run_emn001_matched_benchmark.sh smoke|cohort|depth NEW_OUTPUT_DIR" >&2
    exit 2
fi
mode=$1
output=$2
extra=()
case "$mode" in
    smoke)
        input=results/damage-string-graph-emn001-smoke-1000-v1/reads-1000.fq.gz
        count=1000
        timeout_seconds=300
        ;;
    cohort)
        input=results/damage-string-graph-emn001-smoke-50000-v1/reads-50000.fq.gz
        count=50000
        timeout_seconds=1800
        extra+=(--reference data/carpedeam_p0/simulated/synth-EMN001/upload/synth-EMN001/refs/all.fa
                --metaquast /root/miniforge3/envs/quast/bin/metaquast.py)
        ;;
    depth)
        input=data/carpedeam_p0/simulated/synth-EMN001/upload/synth-EMN001/p0-subsets/EMN001-simulated-100k-min31.fq.gz
        count=100000
        timeout_seconds=1800
        extra+=(--nested-input results/damage-string-graph-emn001-smoke-50000-v1/reads-50000.fq.gz)
        ;;
    *) echo "Expected smoke, cohort or depth" >&2; exit 2 ;;
esac
PYTHONPATH=src:experiments python3 experiments/matched_fastq_benchmark.py \
    --input "$input" --profile-prefix results/raw-consensus-100k/profile \
    --output "$output" --max-reads "$count" --min-length 31 \
    --timeout-seconds "$timeout_seconds" --memory-mib 8192 \
    --carpedeam /root/miniforge3/envs/carpedeam/bin/carpedeam "${extra[@]}"
cat "$output/metrics.tsv"
