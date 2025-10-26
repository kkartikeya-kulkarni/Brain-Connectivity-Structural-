#!/usr/bin/env bash

# wmfn_register.sh  
# Author  : Kulkarni Kartikeya
# Purpose : This script registers the ROIs from MNI space to subject space

#
# USAGE
#   bash dallas_wmfn_register.sh \

#       --root /path/to/dataset \

#       [--pattern "sub-*/ses-*/dwi"] \

#       [--subjects "sub-01 sub-02"] \

#       [--dry-run]
#
# ENV VARS (fallbacks)
#   DATA_ROOT   : dataset root (BIDS); overrides --root if set
#   SUBJECTS    : space-separated IDs (e.g., "sub-01 sub-02"); overrides discovery
#   SUB_GLOB    : glob for subject/session (default: "sub-*/ses-*")
#
# NOTES
# - This script discovers subjects under $DATA_ROOT matching $SUB_GLOB and expects BIDS dwi/func/anat.
# - Windows paths must be adapted (use WSL or POSIX paths inside containers).
# - The original logic is preserved below after the subject-discovery section.
#
set -euo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] Failed at line $LINENO" >&2' ERR

# ----------------------------- Parse arguments ------------------------------
DATA_ROOT="${DATA_ROOT:-}"
SUB_GLOB="${SUB_GLOB:-sub-*/ses-*}"
SUBJECTS="${SUBJECTS:-}"
DRYRUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --root) DATA_ROOT="$2"; shift 2;;
    --pattern) SUB_GLOB="$2"; shift 2;;
    --subjects) SUBJECTS="$2"; shift 2;;
    --dry-run) DRYRUN=1; shift;;
    -h|--help)
      sed -n '1,80p' "$0"; exit 0;;
    *) echo "[WARN] Unknown arg: $1" >&2; shift;;
  esac
done

if [[ -z "${DATA_ROOT}" ]]; then
  echo "[ERR] --root or DATA_ROOT is required." >&2
  exit 2
fi

# ----------------------- Subject discovery (BIDS-like) ----------------------
declare -a ALL_SUBS=()
if [[ -n "${SUBJECTS}" ]]; then
  for s in $SUBJECTS; do ALL_SUBS+=("$s"); done
else
  while IFS= read -r -d '' sesdir; do
    sid="$(basename "$(dirname "$sesdir")")"
    sess="$(basename "$sesdir")"
    ALL_SUBS+=("$sid/${sess}")
  done < <(find "$DATA_ROOT" -maxdepth 2 -type d -path "$DATA_ROOT/$SUB_GLOB" -print0 | sort -z)
fi

echo "[INFO] DATA_ROOT = $DATA_ROOT"
echo "[INFO] Found ${#ALL_SUBS[@]} subject-session entries."

if [[ $DRYRUN -eq 1 ]]; then
  printf '%s\n' "${ALL_SUBS[@]}"
  echo "[INFO] Dry run complete."
  exit 0
fi

# ORIGINAL LOGIC 

set -euo pipefail

ROOT="/mnt/f/Dallas_Data"
WMFN_DIR="/mnt/f/Dallas_Data/WMFN_MNI"
MNI_TEMPLATE="$FSLDIR/data/standard/MNI152_T1_2mm.nii.gz"

for SUBJ in $(ls -d "$ROOT"/sub-* | sort -V); do
    SUBJ_ID=$(basename "$SUBJ")
    echo " Processing $SUBJ_ID"

    DWI="$SUBJ/dwi/${SUBJ_ID}_ses-wave1_acq-DTI_run-1_dwi.nii.gz"
    T1="$SUBJ/anat/${SUBJ_ID}_ses-wave1_acq-MPRAGE_run-1_T1w.nii.gz"

    XFM_DIR="$SUBJ/dwi/xfm"
    FN_OUTDIR="$XFM_DIR/registered_WMFN_to_DWI"
    mkdir -p "$XFM_DIR" "$FN_OUTDIR"

    if [[ ! -f "$DWI" ]]; then echo "   ✗ Missing DWI: $DWI"; continue; fi
    if [[ ! -f "$T1"  ]]; then echo "   ✗ Missing T1 : $T1";  continue; fi

    # Step 1: Extract b0
    B0="$XFM_DIR/b0.nii.gz"
    if [[ ! -f "$B0" ]]; then
        echo "  ➤ Extracting b0 volume..."
        fslroi "$DWI" "$B0" 0 1
    fi

    # Step 2: T1 → MNI + inverse
    echo "   Registering T1 to MNI..."
    flirt -in "$T1" -ref "$MNI_TEMPLATE" -omat "$XFM_DIR/T1_to_MNI.mat" -out "$XFM_DIR/T1_in_MNI.nii.gz"
    convert_xfm -inverse -omat "$XFM_DIR/MNI_to_T1.mat" "$XFM_DIR/T1_to_MNI.mat"

    # Step 3: T1 → DWI (b0)
    echo "   Registering T1 to b0..."
    flirt -in "$T1" -ref "$B0" -omat "$XFM_DIR/T1_to_DWI.mat" -dof 6 -out "$XFM_DIR/T1_in_DWI.nii.gz"

    # Step 4: Combine transforms (MNI → T1 → DWI)
    echo "   Concatenating transforms..."
    convert_xfm -omat "$XFM_DIR/MNI_to_DWI.mat" -concat "$XFM_DIR/T1_to_DWI.mat" "$XFM_DIR/MNI_to_T1.mat"

    # Step 5: Warp WMFN atlases
    for i in {1..10}; do
        for HEMI in l r; do
            FN_SRC="${WMFN_DIR}/wmfn${i}_${HEMI}.nii"
            [[ -f "$FN_SRC" ]] || FN_SRC="${WMFN_DIR}/wmfn${i}_${HEMI}.nii.gz"

            if [[ ! -f "$FN_SRC" ]]; then
                echo "    Missing atlas: wmfn${i}_${HEMI}.nii(.gz)"
                continue
            fi

            FN_DEST="${FN_OUTDIR}/wmfn${i}_${HEMI}_inDWI.nii.gz"
            echo "   Warping wmfn${i}_${HEMI} to DWI space..."
            flirt -in "$FN_SRC" -ref "$B0" \
                  -applyxfm -init "$XFM_DIR/MNI_to_DWI.mat" \
                  -out "$FN_DEST" -interp nearestneighbour
        done
    done

    echo " Finished $SUBJ_ID"
    echo
done