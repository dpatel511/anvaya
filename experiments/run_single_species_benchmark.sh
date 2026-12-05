#!/usr/bin/env bash
# User-run source reference and FASTQs only; agent tests use tiny generated references.
set -euo pipefail
if [[ $# -ne 2 || ( "$1" != smoke && "$1" != cohort ) ]]; then
    echo "Usage: bash experiments/run_single_species_benchmark.sh smoke|cohort NEW_OUTPUT_DIR" >&2
    exit 2
fi
if [[ -e "$2" ]]; then
    echo "Output already exists: $2" >&2
    exit 2
fi
reference=data/single-species/NC_000964.3.fasta
if [[ ! -f "$reference" ]]; then
    mkdir -p data/single-species
    curl --fail --location --retry 2 \
        'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000964.3&rettype=fasta&retmode=text' \
        -o "$reference.download"
    mv "$reference.download" "$reference"
fi
extra=()
if [[ "$1" == smoke ]]; then
    extra+=(--smoke)
fi
PYTHONPATH=src:experiments python3 experiments/single_species_benchmark.py \
    --reference "$reference" --output "$2" \
    --carpedeam /root/miniforge3/envs/carpedeam/bin/carpedeam \
    --quast /root/miniforge3/envs/quast/bin/quast.py "${extra[@]}"
