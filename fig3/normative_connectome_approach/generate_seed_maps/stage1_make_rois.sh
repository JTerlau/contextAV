#!/bin/bash
###############################################################################
# stage1_make_rois.sh  --  Stage 1: seed CSV -> spherical seed ROIs (MATLAB)
#
# Submitted by submit_seed_maps.sh, which passes CSV_FILE, SEED_DIR, RADIUS_MM,
# LEAD_DIR, SPM_DIR, MATLAB_MODULE and STAGE_DIR through the environment.
# Resources, job name and logs are set on the sbatch command line.
###############################################################################

set -euo pipefail

if [ -n "${MATLAB_MODULE:-}" ]; then module load "$MATLAB_MODULE"; fi
cd "$STAGE_DIR"

echo "Stage 1: generating seed ROIs"
echo "  CSV        : $CSV_FILE"
echo "  Output dir : $SEED_DIR"
echo "  Radius     : ${RADIUS_MM} mm"

matlab -batch "make_seed_rois('$CSV_FILE','$SEED_DIR',${RADIUS_MM},'$LEAD_DIR','$SPM_DIR')"

echo "Stage 1 done."
