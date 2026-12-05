#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 experiments/paired_input_preflight.py \
  --left data/carpedeam_p0/empirical/TAF016.B0101/subsets/TAF016.B0101_100k_1.fastq.gz \
  --right data/carpedeam_p0/empirical/TAF016.B0101/subsets/TAF016.B0101_100k_2.fastq.gz \
  --original-left data/carpedeam_p0/empirical/TAF016.B0101/ERR3579811_1.fastq.gz \
  --original-right data/carpedeam_p0/empirical/TAF016.B0101/ERR3579811_2.fastq.gz \
  --processed results/taf016-fastp-100k-v1 \
  --metadata data/carpedeam_p0/metadata/PRJEB34569-runs.tsv \
  --output results/taf016-paired-preflight-20260929-v1.json
