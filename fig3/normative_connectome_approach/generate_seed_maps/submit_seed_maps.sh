#!/bin/bash
###############################################################################
# submit_seed_maps.sh  --  normative seed-to-voxel connectivity maps
#
# From a CSV of MNI coordinates, builds a spherical seed ROI per row and runs
# Lead-DBS Lead-Mapper on every seed, producing one whole-brain functional
# and/or structural connectivity map per seed. Everything is submitted to SLURM
# in one go, as three stages chained by dependencies.
#
# Usage:
#   bash submit_seed_maps.sh --csv <seeds.csv> --run <run_folder> [options]
#
# Required:
#   --csv <file>        one seed per row: subj (or subject), elec, X, Y, Z
#                       (MNI152NLin2009bAsym mm; 'elec' = any per-subject id)
#   --run <folder>      output folder for this run (created if needed)
#
# Modality:
#   --modality <m>      func (default) | struc | both
#   --skip-roi          reuse <run>/seed_rois from an earlier run instead of
#                       regenerating them (e.g. add struc to a finished func run)
#
# Options:
#   --connectome <c>    functional connectome: alias (gsp, gsp-100, ppmi, ...)
#                       or verbatim Lead-DBS string  (default: config.sh)
#   --struc-connectome <c>  structural connectome: alias (hcp32) or dMRI
#                       folder name                  (default: config.sh)
#   --struc-espace <n>  structural output grid 1=2mm 2=1mm 3=5mm  (default 1)
#   --radius <mm>       seed sphere radius            (default 5)
#   --batch-size <n>    seeds per Lead-DBS job        (default 50)
#   --chunk <n>         prefs.lcm.chunk               (default 10)
#   --array-range <r>   run only some Stage 3 batches, e.g. 1 or 2-81 or 5,9,12-20
#   --template <json>   Lead-DBS job template (default lead_mapper_template.json)
#   --lead-dir / --spm-dir / --matlab-module / --python-bin
#                       override the values in config.sh
#
# Each option also has an environment-variable equivalent (MODALITY, RADIUS_MM,
# BATCH_SIZE, ... and FMAP_*/STRUC_* for SLURM resources). Flags win.
#
# Output layout under <run>:
#   seed_rois/<subj>_<elec>_roi.nii            seed ROIs (shared by func/struc)
#   all_seeds.txt, batch_seeds/seeds_NNN.txt   seed lists
#   jobs/, output_seed_maps/maps_NNN/          func job JSONs / maps (*AvgRFz*.nii, ...)
#   jobs_struc/, output_seed_maps_struc/maps_NNN/  struc job JSONs / maps (*_strucmap.nii)
#   logs/                                      one log per stage / array task
#
# Stages:
#   1  stage1_make_rois.sh        make_seed_rois.m     CSV -> seed ROIs
#   2  stage2_prepare_batches.sh  prepare_batches.py   seed lists + job JSONs
#   3  stage3_run_maps.sh         Lead-DBS             one SLURM array per modality
###############################################################################

set -euo pipefail

STAGE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$STAGE_DIR")"
source "$ROOT_DIR/config.sh"

TEMPLATE_JSON="${TEMPLATE_JSON:-$STAGE_DIR/lead_mapper_template.json}"
MODALITY="${MODALITY:-func}"
SKIP_ROI="${SKIP_ROI:-false}"
RADIUS_MM="${RADIUS_MM:-5}"
BATCH_SIZE="${BATCH_SIZE:-50}"
CHUNK="${CHUNK:-10}"
CONNECTOME="${CONNECTOME:-$FUNC_CONNECTOME}"
STRUC_ESPACE="${STRUC_ESPACE:-1}"
ARRAY_RANGE="${ARRAY_RANGE:-}"

# SLURM resources per stage
ROI_PARTITION="${ROI_PARTITION:-$DEFAULT_PARTITION}";   ROI_TIME="${ROI_TIME:-1-00:00:00}"
ROI_CPUS="${ROI_CPUS:-4}";                              ROI_MEM="${ROI_MEM:-16G}"
PREP_PARTITION="${PREP_PARTITION:-$DEFAULT_PARTITION}"; PREP_TIME="${PREP_TIME:-00:30:00}"
PREP_CPUS="${PREP_CPUS:-1}";                            PREP_MEM="${PREP_MEM:-8G}"
FMAP_PARTITION="${FMAP_PARTITION:-$DEFAULT_PARTITION}"; FMAP_TIME="${FMAP_TIME:-1-00:00:00}"
FMAP_CPUS="${FMAP_CPUS:-4}";                            FMAP_MEM="${FMAP_MEM:-32000}"
# structural tasks load the whole fibre set once per task
STRUC_PARTITION="${STRUC_PARTITION:-$FMAP_PARTITION}";  STRUC_TIME="${STRUC_TIME:-$FMAP_TIME}"
STRUC_CPUS="${STRUC_CPUS:-$FMAP_CPUS}";                 STRUC_MEM="${STRUC_MEM:-$FMAP_MEM}"

CSV_FILE=""; BASE_DIR=""
while [ "$#" -gt 0 ]; do
    case "$1" in
        --csv)              CSV_FILE="$2";         shift 2 ;;
        --run)              BASE_DIR="$2";         shift 2 ;;
        --modality)         MODALITY="$2";         shift 2 ;;
        --skip-roi)         SKIP_ROI=true;         shift ;;
        --connectome)       CONNECTOME="$2";       shift 2 ;;
        --struc-connectome) STRUC_CONNECTOME="$2"; shift 2 ;;
        --struc-espace)     STRUC_ESPACE="$2";     shift 2 ;;
        --radius)           RADIUS_MM="$2";        shift 2 ;;
        --batch-size)       BATCH_SIZE="$2";       shift 2 ;;
        --chunk)            CHUNK="$2";            shift 2 ;;
        --array-range)      ARRAY_RANGE="$2";      shift 2 ;;
        --template)         TEMPLATE_JSON="$2";    shift 2 ;;
        --lead-dir)         LEAD_DIR="$2";         shift 2 ;;
        --spm-dir)          SPM_DIR="$2";          shift 2 ;;
        --matlab-module)    MATLAB_MODULE="$2";    shift 2 ;;
        --python-bin)       PYTHON_BIN="$2";       shift 2 ;;
        -h|--help)          sed -n '2,58p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "Unknown option: $1 (see --help)" >&2; exit 1 ;;
    esac
done

[ -n "$CSV_FILE" ] && [ -n "$BASE_DIR" ] || {
    echo "Usage: $0 --csv <seeds.csv> --run <run_folder> [options]   (--help for all)" >&2; exit 1; }
case "$MODALITY" in
    func)  MODS=(func) ;;
    struc) MODS=(struc) ;;
    both)  MODS=(func struc) ;;
    *) echo "ERROR: --modality must be func, struc or both (got '$MODALITY')" >&2; exit 1 ;;
esac
check_config
[ -f "$CSV_FILE" ]      || { echo "ERROR: CSV not found: $CSV_FILE" >&2; exit 1; }
[ -f "$TEMPLATE_JSON" ] || { echo "ERROR: template JSON not found: $TEMPLATE_JSON" >&2; exit 1; }
CSV_FILE="$(readlink -f "$CSV_FILE")"

mkdir -p "$BASE_DIR"; BASE_DIR="$(readlink -f "$BASE_DIR")"
SEED_DIR="$BASE_DIR/seed_rois"
BATCH_DIR="$BASE_DIR/batch_seeds"
JOBS_DIR="$BASE_DIR/jobs"
MAPS_DIR="$BASE_DIR/output_seed_maps"
STRUC_JOBS_DIR="$BASE_DIR/jobs_struc"
STRUC_MAPS_DIR="$BASE_DIR/output_seed_maps_struc"
LOG_DIR="$BASE_DIR/logs"
ALL_SEEDS="$BASE_DIR/all_seeds.txt"
mkdir -p "$SEED_DIR" "$BATCH_DIR" "$LOG_DIR"

# Structural maps read templates/spacedefinitions/<grid>.nii. If only the
# .nii.gz exists, Lead-DBS unzips and deletes it for every seed, and parallel
# array tasks crash on each other ("Cannot overwrite file ... already open").
if [[ " ${MODS[*]} " == *" struc "* ]]; then
    case "$STRUC_ESPACE" in 2) grid=111 ;; 3) grid=555 ;; *) grid=222 ;; esac
    SPACEDEF="$LEAD_DIR/templates/spacedefinitions"
    if [ ! -f "$SPACEDEF/$grid.nii" ]; then
        echo "ERROR: structural runs need an unzipped template: $SPACEDEF/$grid.nii" >&2
        if [ -f "$SPACEDEF/$grid.nii.gz" ]; then
            echo "       Run once, with no struc jobs running:" >&2
            echo "         cd '$SPACEDEF' && gunzip -k $grid.nii.gz" >&2
        fi
        exit 1
    fi
    STRUC_DIR_NAME="$STRUC_CONNECTOME"
    [[ "${STRUC_CONNECTOME,,}" == hcp32 || "${STRUC_CONNECTOME,,}" == hcp ]] && STRUC_DIR_NAME="MGH-USC HCP 32 (Horn 2017)"
    [ -f "$LEAD_DIR/connectomes/dMRI/$STRUC_DIR_NAME/data.mat" ] || {
        echo "ERROR: structural connectome not found: $LEAD_DIR/connectomes/dMRI/$STRUC_DIR_NAME/data.mat" >&2; exit 1; }
fi

if [ "$SKIP_ROI" = true ]; then
    n_existing=$(find "$SEED_DIR" -maxdepth 1 -name '*_roi.nii' | wc -l)
    [ "$n_existing" -gt 0 ] || { echo "ERROR: --skip-roi but no *_roi.nii in $SEED_DIR" >&2; exit 1; }
fi

# Upper bound on the number of batches (Stage 2 computes the real count;
# surplus array tasks exit cleanly).
n_rows=$(( $(grep -cve '^[[:space:]]*$' "$CSV_FILE") - 1 ))
[ "$n_rows" -gt 0 ] || { echo "ERROR: no data rows in $CSV_FILE" >&2; exit 1; }
n_batches=$(( (n_rows + BATCH_SIZE - 1) / BATCH_SIZE ))
array_spec="${ARRAY_RANGE:-1-$n_batches}"

echo "=============================================================="
echo " Seed maps"
echo "   CSV        : $CSV_FILE  ($n_rows seeds)"
echo "   Run folder : $BASE_DIR"
echo "   Modality   : $MODALITY"
echo "   Batches    : $n_batches  (batch size $BATCH_SIZE)"
for m in "${MODS[@]}"; do
    [ "$m" = func ]  && echo "   Func conn  : $CONNECTOME"
    [ "$m" = struc ] && echo "   Struc conn : $STRUC_CONNECTOME  (espace $STRUC_ESPACE)"
done
echo "   Array      : $array_spec"
[ "$SKIP_ROI" = true ] && echo "   Seeds      : reusing $SEED_DIR"
echo "=============================================================="

# Variables reach the stage scripts through the environment (--export=ALL);
# passing them in --export=... would break on values containing commas.
export STAGE_DIR LEAD_DIR SPM_DIR MATLAB_MODULE PYTHON_BIN
export CSV_FILE SEED_DIR RADIUS_MM BATCH_DIR ALL_SEEDS TEMPLATE_JSON BATCH_SIZE CHUNK
export JOBS_DIR MAPS_DIR STRUC_JOBS_DIR STRUC_MAPS_DIR CONNECTOME STRUC_CONNECTOME STRUC_ESPACE

# ---- Stage 1: seed ROIs ------------------------------------------------------
dep2=()
if [ "$SKIP_ROI" = true ]; then
    echo "Stage 1 (seed ROIs)    skipped (--skip-roi)"
else
    jid1=$(sbatch --parsable --export=ALL --job-name=seed_rois \
        --partition="$ROI_PARTITION" --time="$ROI_TIME" \
        --nodes=1 --ntasks=1 --cpus-per-task="$ROI_CPUS" --mem-per-cpu="$ROI_MEM" \
        --output="$LOG_DIR/01_seed_rois_%j.out" --error="$LOG_DIR/01_seed_rois_%j.err" \
        "$STAGE_DIR/stage1_make_rois.sh")
    echo "Stage 1 (seed ROIs)    submitted: job $jid1"
    dep2=(--dependency=afterok:"$jid1")
fi

# ---- Stage 2: seed lists + job JSONs (one job, so func/struc never race) ------
jid2=$(MODALITY="$MODALITY" sbatch --parsable --export=ALL ${dep2[@]+"${dep2[@]}"} \
    --job-name=prep_batches \
    --partition="$PREP_PARTITION" --time="$PREP_TIME" \
    --nodes=1 --ntasks=1 --cpus-per-task="$PREP_CPUS" --mem-per-cpu="$PREP_MEM" \
    --output="$LOG_DIR/02_prepare_%j.out" --error="$LOG_DIR/02_prepare_%j.err" \
    "$STAGE_DIR/stage2_prepare_batches.sh")
echo "Stage 2 (job JSONs)    submitted: job $jid2"

# ---- Stage 3: one SLURM array per modality -------------------------------------
for m in "${MODS[@]}"; do
    if [ "$m" = func ]; then
        j_dir="$JOBS_DIR"; m_dir="$MAPS_DIR"
        part="$FMAP_PARTITION"; tlim="$FMAP_TIME"; cpus="$FMAP_CPUS"; mem="$FMAP_MEM"
    else
        j_dir="$STRUC_JOBS_DIR"; m_dir="$STRUC_MAPS_DIR"
        part="$STRUC_PARTITION"; tlim="$STRUC_TIME"; cpus="$STRUC_CPUS"; mem="$STRUC_MEM"
    fi
    jid3=$(MODALITY="$m" JOBS_DIR="$j_dir" MAPS_DIR="$m_dir" \
        sbatch --parsable --export=ALL --dependency=afterok:"$jid2" \
        --job-name="${m}maps_seeds" --array="$array_spec" \
        --partition="$part" --time="$tlim" \
        --nodes=1 --ntasks=1 --cpus-per-task="$cpus" --mem-per-cpu="$mem" \
        --output="$LOG_DIR/03_${m}maps_%a.out" --error="$LOG_DIR/03_${m}maps_%a.err" \
        "$STAGE_DIR/stage3_run_maps.sh")
    echo "Stage 3 ($m maps)    submitted: job $jid3  (array $array_spec)"
    echo "   outputs -> $m_dir/maps_NNN/"
done

echo "--------------------------------------------------------------"
echo "All jobs queued. Track with:  squeue -u \$USER"
echo "=============================================================="
