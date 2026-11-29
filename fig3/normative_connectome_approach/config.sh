#!/bin/bash
###############################################################################
# config.sh  --  site settings shared by every submit script.
#
# Edit this file once per installation. Every value can still be overridden
# for a single run from the environment, e.g.
#     SPM_DIR=/other/spm bash 1_seed_maps/submit_seed_maps.sh ...
# and most submit scripts also accept an equivalent command-line flag, which
# wins over both.
###############################################################################

# ---- software ---------------------------------------------------------------
# Lead-DBS install. Normative connectomes are expected in
#   $LEAD_DIR/connectomes/fMRI/<name>   and   $LEAD_DIR/connectomes/dMRI/<name>
LEAD_DIR="${LEAD_DIR:-/gpfs/milgram/project/helfrich/dc2693/Documents/MATLAB/lead_dbs}"

# SPM12 (or later) install
SPM_DIR="${SPM_DIR:-/gpfs/milgram/project/helfrich/dc2693/Documents/MATLAB/spm}"

# How to get MATLAB on a compute node. Set MATLAB_MODULE="" if `matlab` is
# already on your PATH (no environment modules on your system).
MATLAB_MODULE="${MATLAB_MODULE-MATLAB/2023b}"   # "-": an explicit empty value is kept

PYTHON_BIN="${PYTHON_BIN:-python3}"

# ---- default connectomes ------------------------------------------------------
# Functional: an alias understood by 1_seed_maps/prepare_batches.py (gsp,
# gsp-100, ppmi, ...) or a verbatim Lead-DBS string "<name>><subset>".
FUNC_CONNECTOME="${FUNC_CONNECTOME:-gsp}"
# Structural: the folder name under $LEAD_DIR/connectomes/dMRI/
STRUC_CONNECTOME="${STRUC_CONNECTOME:-MGH-USC HCP 32 (Horn 2017)}"

# ---- SLURM --------------------------------------------------------------------
# Partition used when a script's own *_PARTITION variable isn't set.
DEFAULT_PARTITION="${DEFAULT_PARTITION:-day}"


###############################################################################
# Helpers used by the submit scripts (no need to edit below this line)
###############################################################################

# Shell snippet that makes `matlab` available (empty if no module is needed).
matlab_setup() {
    if [ -n "$MATLAB_MODULE" ]; then echo "module load $MATLAB_MODULE;"; fi
}

# Load MATLAB in the current shell (for --local runs).
load_matlab() {
    if [ -n "$MATLAB_MODULE" ] && command -v module >/dev/null 2>&1; then
        module load "$MATLAB_MODULE"
    fi
    command -v matlab >/dev/null 2>&1 || { echo "ERROR: matlab not found on PATH" >&2; exit 1; }
}

# Stop early if the paths above were never set.
check_config() {
    [ -d "$LEAD_DIR" ] || { echo "ERROR: LEAD_DIR not found: '$LEAD_DIR' (edit config.sh or set LEAD_DIR)" >&2; exit 1; }
    [ -d "$SPM_DIR" ]  || { echo "ERROR: SPM_DIR not found: '$SPM_DIR' (edit config.sh or set SPM_DIR)" >&2; exit 1; }
}
