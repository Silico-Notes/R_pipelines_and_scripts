#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-./data}"
OUT_DIR="${OUT_DIR:-./results}"
DOCKER_IMAGE="${DOCKER_IMAGE:-rnaseq/r_de:latest}"

echo "=== Launching External Cohort Validation in Docker ==="
docker run --rm \
    -v "$(pwd):/scripts:ro" \
    -v "${PROJECT_DIR}:/data:ro" \
    -v "${OUT_DIR}:/results:rw" \
    -e PROJECT_DIR=/data \
    -e OUT_DIR=/results \
    -w /results \
    "${DOCKER_IMAGE}" Rscript /scripts/04_external_validation_tcga_gtex/module_2_03_tcga_gtex_validation.R

echo "External validation completed successfully."
