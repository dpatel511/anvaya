#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH=src:experiments
ulimit -v 8388608
timeout --kill-after=30s 3600s results/taf016-profile-tools-venv/bin/python \
  experiments/taf016_damage_counts.py \
  --left data/carpedeam_p0/empirical/TAF016.B0101/subsets/TAF016.B0101_100k_1.fastq.gz \
  --right data/carpedeam_p0/empirical/TAF016.B0101/subsets/TAF016.B0101_100k_2.fastq.gz \
  --reference data/carpedeam_p0/simulated/synth-EMN001/upload/synth-EMN001/refs/all.fa \
  --adapterremoval /root/miniforge3/envs/carpedeam-prep/bin/AdapterRemoval \
  --bwa /root/miniforge3/envs/anvaya/bin/bwa \
  --samtools /root/miniforge3/envs/anvaya/bin/samtools \
  --mapdamage /mnt/e/Projects/anvaya/results/taf016-profile-tools-venv/bin/mapDamage \
  --output results/taf016-damage-counts-100k-v1
