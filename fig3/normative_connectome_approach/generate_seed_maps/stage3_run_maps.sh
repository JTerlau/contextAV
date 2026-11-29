#!/bin/bash
###############################################################################
# stage3_run_maps.sh  --  Stage 3: normative connectivity maps (func or struc).
#
# Runs as a SLURM array (1..n_batches). Array task N processes
#     job JSON : $JOBS_DIR/run_${MODALITY}_seed_lead_job_NNN.json
#     output   : $MAPS_DIR/maps_NNN/
# with Lead-DBS `lead('execute', json)`.
#
# MODALITY=func  : Lead-DBS writes the *_AvgR*.nii maps straight into maps_NNN/.
# MODALITY=struc : Lead-DBS ignores lcm.odir for structural seed maps and writes
#                  <seed>_conn-<tag>_strucmap.nii next to each seed (seed_rois/).
#                  This script moves them into maps_NNN/ afterwards -- also when
#                  MATLAB fails partway, so finished maps are never stranded.
#                  Seeds without a map are reported as either
#                    "no fibres cross ..." -> Lead-DBS found no fibres (a real zero)
#                    "NOT COMPUTED ..."     -> Lead-DBS stopped before the seed;
#                                              the task fails so it can be rerun.
#
# Submitted by submit_seed_maps.sh; resources and logs are set there.
###############################################################################

set -euo pipefail

if [ -n "${MATLAB_MODULE:-}" ]; then module load "$MATLAB_MODULE"; fi

MODALITY="${MODALITY:-func}"
TASK_ID=$(printf "%03d" "$SLURM_ARRAY_TASK_ID")
JSON_FILE="$JOBS_DIR/run_${MODALITY}_seed_lead_job_${TASK_ID}.json"
OUT_DIR="$MAPS_DIR/maps_${TASK_ID}"
SEED_LIST="$BATCH_DIR/seeds_${TASK_ID}.txt"

# The array size is an upper bound (CSV rows). If some ROIs failed in Stage 1
# there are fewer batches than array tasks -- skip cleanly.
if [ ! -f "$JSON_FILE" ]; then
    echo "No job JSON for task ${TASK_ID} ($JSON_FILE) -- nothing to do, skipping."
    exit 0
fi

mkdir -p "$OUT_DIR"

echo "Stage 3 [$MODALITY] task ${TASK_ID}"
echo "  JSON   : $JSON_FILE"
echo "  Output : $OUT_DIR"

# Keep MATLAB's output so a missing strucmap can be attributed to "no fibres"
# (Lead-DBS prints a warning) vs. a crash.
ML_LOG="$(mktemp "${TMPDIR:-/tmp}/lead_${MODALITY}_${TASK_ID}_XXXX.log")"
trap 'rm -f "$ML_LOG"' EXIT

status=0
matlab -batch "addpath(genpath('$SPM_DIR')); addpath(genpath('$LEAD_DIR')); lead('execute','$JSON_FILE');" \
    2>&1 | tee "$ML_LOG" || status=${PIPESTATUS[0]}

if [ "$MODALITY" = "struc" ]; then
    n_moved=0; n_nofib=0; n_notrun=0
    while IFS= read -r seed || [ -n "$seed" ]; do
        [ -z "$seed" ] && continue
        stem="${seed%.nii}"
        shopt -s nullglob
        maps=( "${stem}"_conn-*_strucmap.nii )
        shopt -u nullglob
        if [ "${#maps[@]}" -eq 0 ]; then
            if grep -A2 "No connected fibers" "$ML_LOG" | grep -qF "$seed"; then
                echo "  no fibres cross $(basename "$seed")  (no map written; a real zero)"
                n_nofib=$((n_nofib + 1))
            else
                echo "  NOT COMPUTED: $(basename "$seed")  (Lead-DBS stopped before reaching it)"
                n_notrun=$((n_notrun + 1))
            fi
            continue
        fi
        mv -f "${maps[@]}" "$OUT_DIR"/
        n_moved=$((n_moved + ${#maps[@]}))
    done < "$SEED_LIST"
    echo "  Moved $n_moved strucmap(s) to $OUT_DIR | no fibres: $n_nofib | not computed: $n_notrun"
    if [ "$n_notrun" -gt 0 ] && [ "$status" -eq 0 ]; then status=1; fi
fi

if [ "$status" -ne 0 ]; then
    echo "Stage 3 [$MODALITY] task ${TASK_ID} FAILED (status $status)." >&2
    exit "$status"
fi
echo "Stage 3 [$MODALITY] task ${TASK_ID} done."
