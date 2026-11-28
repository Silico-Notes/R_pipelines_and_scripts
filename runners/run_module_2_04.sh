#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-./data}"
OUT_DIR="${OUT_DIR:-./results}"
DOCKER_IMAGE="${DOCKER_IMAGE:-rnaseq/r_de:latest}"

echo "=== Launching Biotype Stratification & Enrichment in Docker ==="
docker run --rm \
    -v "$(pwd):/scripts:ro" \
    -v "${PROJECT_DIR}:/data:ro" \
    -v "${OUT_DIR}:/results:rw" \
    -e PROJECT_DIR=/data \
    -e OUT_DIR=/results \
    -w /results \
    "${DOCKER_IMAGE}" Rscript /scripts/05_enrichment_and_delncrna/module_2_04_delncrna_and_go_kegg_enrichment.R

echo "Enrichment analysis completed successfully."
