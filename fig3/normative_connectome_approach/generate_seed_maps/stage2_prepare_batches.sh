#!/bin/bash
###############################################################################
# stage2_prepare_batches.sh  --  Stage 2: list seeds, batch them, write the
# Lead-DBS job JSONs (prepare_batches.py).
#
# Submitted by submit_seed_maps.sh (after Stage 1 unless --skip-roi); all
# inputs arrive through the environment. MODALITY = func | struc | both.
###############################################################################

set -euo pipefail

cd "$STAGE_DIR"

echo "Stage 2: preparing batches and job JSONs (modality: ${MODALITY:-func})"

"${PYTHON_BIN:-python3}" prepare_batches.py \
    --seed-dir   "$SEED_DIR" \
    --batch-dir  "$BATCH_DIR" \
    --all-seeds  "$ALL_SEEDS" \
    --template   "$TEMPLATE_JSON" \
    --lead-dir   "$LEAD_DIR" \
    --batch-size "$BATCH_SIZE" \
    --chunk      "$CHUNK" \
    --modality   "${MODALITY:-func}" \
    --jobs-dir   "$JOBS_DIR" \
    --maps-dir   "$MAPS_DIR" \
    --struc-jobs-dir "$STRUC_JOBS_DIR" \
    --struc-maps-dir "$STRUC_MAPS_DIR" \
    --struc-connectome "${STRUC_CONNECTOME:-hcp32}" \
    --struc-espace "${STRUC_ESPACE:-1}" \
    ${CONNECTOME:+--connectome "$CONNECTOME"}

echo "Stage 2 done."
