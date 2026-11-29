#!/bin/bash
###############################################################################
# submit_parcel_connectivity.sh  --  seed -> parcel structural connectivity
#
# Runs seed_parcel_connectivity.m: for every seed, the fraction of its
# connectome fibres that END in each parcel of an atlas (endpoint definition;
# --with-passthrough also computes the pass-through definition).
#
# Usage:
#   bash submit_parcel_connectivity.sh --csv <seeds.csv> --seed-dir <run>/seed_rois \
#                                      --atlas <atlas.nii[.gz]> --outdir <folder> [options]
#
# Required:
#   --csv <file>           seeds (subj/subject, elec, X, Y, Z; optional group column)
#   --seed-dir <dir>       the run's seed_rois folder
#   --atlas <file>         parcellation .nii or .nii.gz (integer labels) in
#                          MNI152NLin2009bAsym if possible (gz is unzipped for SPM)
#   --outdir <dir>         output folder
#
# Options:
#   --labels <file>        label file, one "<id> <name> ..." per line (extra
#                          columns such as colours are ignored). Default: a
#                          same-stem .txt next to the atlas (Schaefer
#                          "*_order.txt" naming is recognised).
#   --group-column <col>   CSV column defining groups for group summaries
#                          (default: none -> all seeds form one group)
#   --seed-rule <r>        pass (default: fibre crosses the seed) | end (a fibre
#                          endpoint lies within --seed-radius of the seed)
#   --seed-radius <mm>     for --seed-rule end                (default 3)
#   --endpoint-radius <mm> radial search from fibre endpoints (default 3)
#   --keep-seed-parcel     keep the parcel containing the seed (default: excluded)
#   --with-passthrough     also compute pass-through matrices (~2x runtime)
#   --struc-connectome <c> dMRI connectome folder (default: config.sh)
#   --lead-dir / --spm-dir override config.sh
#   --local                run here instead of submitting to SLURM
#
# Outputs (in --outdir):
#   sc_endpoint_counts.csv     seeds x parcels: fibres ending in each parcel
#   sc_endpoint_prop.csv       same / the seed's total fibres (comparable profiles)
#   sc_passthrough_*.csv       with --with-passthrough
#   sc_group_x_parcel.csv      per group x parcel: mean proportion, fraction of
#                              seeds connected, n seeds
#   sc_seed_parcel_connectivity.mat   all of the above as arrays
#   atlas/                     the unzipped atlas + label file actually used
#   logs/
#
# SLURM resources: SP_PARTITION, SP_TIME, SP_CPUS, SP_MEM (environment).
# Time format is D-HH:MM:SS, e.g. SP_TIME=2-00:00:00 for two days.
###############################################################################

set -euo pipefail

STAGE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$STAGE_DIR")"
source "$ROOT_DIR/config.sh"

SP_PARTITION="${SP_PARTITION:-$DEFAULT_PARTITION}";  SP_TIME="${SP_TIME:-1-00:00:00}"
SP_CPUS="${SP_CPUS:-4}";                             SP_MEM="${SP_MEM:-32000}"

CSV_FILE=""; SEED_DIR=""; OUT_DIR=""; ATLAS=""; LABELS=""; GROUP_COL=""
SEED_RULE="pass"; SEED_RADIUS=3; ENDPOINT_RADIUS=3; EXCLUDE_SEED=true
PASS_THROUGH=false; RUN_LOCAL=false

while [ "$#" -gt 0 ]; do
    case "$1" in
        --csv)              CSV_FILE="$2";         shift 2 ;;
        --seed-dir)         SEED_DIR="$2";         shift 2 ;;
        --outdir)           OUT_DIR="$2";          shift 2 ;;
        --atlas)            ATLAS="$2";            shift 2 ;;
        --labels)           LABELS="$2";           shift 2 ;;
        --group-column)     GROUP_COL="$2";        shift 2 ;;
        --seed-rule)        SEED_RULE="$2";        shift 2 ;;
        --seed-radius)      SEED_RADIUS="$2";      shift 2 ;;
        --endpoint-radius)  ENDPOINT_RADIUS="$2";  shift 2 ;;
        --keep-seed-parcel) EXCLUDE_SEED=false;    shift ;;
        --with-passthrough) PASS_THROUGH=true;     shift ;;
        --struc-connectome) STRUC_CONNECTOME="$2"; shift 2 ;;
        --lead-dir)         LEAD_DIR="$2";         shift 2 ;;
        --spm-dir)          SPM_DIR="$2";          shift 2 ;;
        --local)            RUN_LOCAL=true;        shift ;;
        -h|--help)          sed -n '2,49p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "Unknown option: $1 (see --help)" >&2; exit 1 ;;
    esac
done

die() { echo "ERROR: $*" >&2; exit 1; }

# ---- preflight checks --------------------------------------------------------
[ -n "$CSV_FILE" ] && [ -n "$SEED_DIR" ] && [ -n "$ATLAS" ] && [ -n "$OUT_DIR" ] \
    || die "--csv, --seed-dir, --atlas and --outdir are required (see --help)"
check_config
[ -f "$CSV_FILE" ] || die "CSV not found: $CSV_FILE"
[ -d "$SEED_DIR" ] || die "seed folder not found: $SEED_DIR"
[ -f "$ATLAS" ]    || die "atlas not found: $ATLAS"
CONN_FILE="$LEAD_DIR/connectomes/dMRI/$STRUC_CONNECTOME/data.mat"
[ -f "$CONN_FILE" ] || die "connectome not found: $CONN_FILE"
case "$SEED_RULE" in pass|end) ;; *) die "--seed-rule must be pass or end" ;; esac

n_seeds=$(find "$SEED_DIR" -maxdepth 1 -name '*_roi.nii' | wc -l)
[ "$n_seeds" -gt 0 ] || die "no *_roi.nii seeds in $SEED_DIR"

# CSV header: required columns (+ group column)
header=$(head -1 "$CSV_FILE" | tr -d '\r' | tr ',' '\n' | sed 's/^"//; s/"$//; s/^[[:space:]]*//; s/[[:space:]]*$//')
has_col() { echo "$header" | grep -qx "$1"; }
{ has_col subj || has_col subject; } || die "CSV needs a 'subj' or 'subject' column. Found: $(echo $header)"
for c in elec X Y Z; do has_col "$c" || die "CSV has no '$c' column. Found: $(echo $header)"; done
if [ -n "$GROUP_COL" ]; then
    has_col "$GROUP_COL" || die "CSV has no '$GROUP_COL' column. Found: $(echo $header)"
fi
n_rows=$(( $(grep -cve '^[[:space:]]*$' "$CSV_FILE") - 1 ))

CSV_FILE="$(readlink -f "$CSV_FILE")"
SEED_DIR="$(readlink -f "$SEED_DIR")"

# ---- atlas: plain .nii with a same-stem label file next to it -----------------
mkdir -p "$OUT_DIR/atlas" "$OUT_DIR/logs"
OUT_DIR="$(readlink -f "$OUT_DIR")"
base="$(basename "$ATLAS")"; stem="${base%.gz}"; stem="${stem%.nii}"
ATLAS_NII="$OUT_DIR/atlas/$stem.nii"
if [[ "$ATLAS" == *.gz ]]; then gunzip -c "$ATLAS" > "$ATLAS_NII"; else cp -f "$ATLAS" "$ATLAS_NII"; fi

if [ -z "$LABELS" ]; then
    adir="$(dirname "$ATLAS")"
    short="$(echo "$stem" | sed -E 's/_FSLMNI152_[0-9.]+mm$//')"      # Schaefer naming
    for cand in "$adir/$stem.txt" "$adir/$short.txt" "$adir/$short.lut" "$adir/${short%_order}.txt"; do
        [ -f "$cand" ] && { LABELS="$cand"; break; }
    done
fi
if [ -n "$LABELS" ]; then
    [ -f "$LABELS" ] || die "label file not found: $LABELS"
    cp -f "$LABELS" "$OUT_DIR/atlas/$stem.txt"
    LABEL_MSG="$LABELS"
else
    LABEL_MSG="NONE FOUND -> parcels will be named parcel_<id> (pass --labels)"
fi

# ---- MATLAB call ----------------------------------------------------------------
ML_CMD="seed_parcel_connectivity('$CSV_FILE','$SEED_DIR','$OUT_DIR'"
ML_CMD="$ML_CMD,'Atlas','$ATLAS_NII','GroupColumn','$GROUP_COL'"
ML_CMD="$ML_CMD,'LeadDir','$LEAD_DIR','Connectome','$STRUC_CONNECTOME'"
ML_CMD="$ML_CMD,'SeedRule','$SEED_RULE','SeedRadiusMM',$SEED_RADIUS,'EndpointRadiusMM',$ENDPOINT_RADIUS"
ML_CMD="$ML_CMD,'ExcludeSeedParcel',$EXCLUDE_SEED,'PassThrough',$PASS_THROUGH,'SPMDir','$SPM_DIR');"

echo "=============================================================="
echo " Seed -> parcel structural connectivity"
echo "   CSV        : $CSV_FILE  ($n_rows seeds)"
echo "   Seed ROIs  : $SEED_DIR  ($n_seeds files)"
echo "   Atlas      : $ATLAS_NII"
echo "   Labels     : $LABEL_MSG"
echo "   Groups     : ${GROUP_COL:-<all seeds one group>}"
echo "   Connectome : $CONN_FILE"
echo "   Seed rule  : $SEED_RULE | endpoint search ${ENDPOINT_RADIUS} mm | seed parcel excluded: $EXCLUDE_SEED"
echo "   Definition : endpoint$([ "$PASS_THROUGH" = true ] && echo ' + pass-through')"
echo "   Output     : $OUT_DIR"
echo "=============================================================="
if [[ "$stem" == *FSLMNI152* || "$stem" == *MNI152NLin6* ]]; then
    echo "NOTE: this atlas looks like FSL MNI152 (NLin6) space; the fibres are in"
    echo "      MNI152NLin2009bAsym -> expect a few mm of misregistration."
fi

if [ "$RUN_LOCAL" = true ]; then
    load_matlab
    (cd "$STAGE_DIR" && matlab -batch "$ML_CMD")
else
    jid=$(sbatch --parsable --job-name=seed2parcel \
        --partition="$SP_PARTITION" --time="$SP_TIME" \
        --nodes=1 --ntasks=1 --cpus-per-task="$SP_CPUS" --mem-per-cpu="$SP_MEM" \
        --output="$OUT_DIR/logs/seed2parcel_%j.out" --error="$OUT_DIR/logs/seed2parcel_%j.err" \
        --wrap="$(matlab_setup) cd '$STAGE_DIR'; matlab -batch \"$ML_CMD\"")
    echo "Submitted: job $jid"
    echo "Logs: $OUT_DIR/logs/seed2parcel_${jid}.out"
fi
