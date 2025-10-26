#!/usr/bin/env bash

# preproc.sh  (Dataset-agnostic / BIDS-friendly)

# Author  : Kulkarni Kartikeya

# USAGE
#   bash dallas_preproc.sh \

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

# Subject discovery (BIDS-like) 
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

# ORIGINAL LOGIC BEGINS 
# The original logic is preserved below. Comments added for clarity.


# MRtrix3 pipeline for DWI datasets under <ROOT>/<sub-XXXX>/dwi/
# Preprocess + tensor fit (FA only) + FODs + 10M tractography + SIFT2 + TDI
# Outputs saved flat inside each subject's dwi/ folder
# Usage:
#   bash run_mrtrix_dwi_FAonly.sh "/mnt/f/Dallas_Data" 8

set -euo pipefail

ROOT="${1:-F:\\Dallas_Data}"
NTHREADS="${2:-8}"

choose_dwi_nii() {
  local dwi_dir="$1"
  local pick
  pick=$(find "$dwi_dir" -maxdepth 1 -type f -iname "*_dwi.nii*" | head -n 1 || true)
  [[ -z "$pick" ]] && pick=$(find "$dwi_dir" -maxdepth 1 -type f -iname "*.nii.gz" | head -n 1 || true)
  echo "$pick"
}

find_grad_files() {
  local dwi_dir="$1"
  local bvals bvecs
  bvals=$(find "$dwi_dir" -maxdepth 1 -type f -iname "*.bval*" | head -n 1 || true)
  bvecs=$(find "$dwi_dir" -maxdepth 1 -type f -iname "*.bvec*" | head -n 1 || true)
  echo "$bvals|$bvecs"
}

find "$ROOT" -type d -name "dwi" | sort -V | while read -r DWI_DIR; do
  SUBJ_ID="$(basename "$(dirname "$DWI_DIR")")"
  echo "======= Processing $SUBJ_ID ======="

  cd "$DWI_DIR"

  # Skip if outputs already exist
  if [[ -f "tracks_10M.tck" && -f "sift2_weights.txt" ]]; then
    echo "[SKIP] $SUBJ_ID: found tracks_10M.tck and sift2_weights.txt; moving to next subject."
    continue
  fi

  DWI_NII=$(choose_dwi_nii "$DWI_DIR")
  IFS='|' read -r BVALS BVECS <<<"$(find_grad_files "$DWI_DIR")"

  if [[ -z "$DWI_NII" || -z "$BVALS" || -z "$BVECS" ]]; then
    echo "[WARN] Missing data in $DWI_DIR. Skipping."
    continue
  fi

  echo "  Using $DWI_NII"

  # Convert
  mrconvert "$DWI_NII" "$DWI_DIR/dwi.mif" -fslgrad "$BVECS" "$BVALS" -force

  # Preprocess
  dwidenoise "$DWI_DIR/dwi.mif" "$DWI_DIR/dwi_denoised.mif" -force
  mrdegibbs "$DWI_DIR/dwi_denoised.mif" "$DWI_DIR/dwi_degibbs.mif" -force

  # Gradient check
  dwigradcheck "$DWI_DIR/dwi_degibbs.mif" \
    -export_grad_fsl "$DWI_DIR/bvecs_checked" "$DWI_DIR/bvals_checked" -force
  mrconvert "$DWI_DIR/dwi_degibbs.mif" "$DWI_DIR/dwi_gc.mif" \
    -fslgrad "$DWI_DIR/bvecs_checked" "$DWI_DIR/bvals_checked" -force

  # Safe default for downstream
  DWI_BC="$DWI_DIR/dwi_gc.mif"

  # Mask
  dwi2mask "$DWI_BC" "$DWI_DIR/mask.mif" -force

  # Tensor + FA only
  dwi2tensor "$DWI_BC" "$DWI_DIR/dt.mif" -mask "$DWI_DIR/mask.mif" -force
  tensor2metric "$DWI_DIR/dt.mif" -fa "$DWI_DIR/fa.mif" -force
  mrconvert "$DWI_DIR/fa.mif" "$DWI_DIR/fa.nii.gz" -force

  # Response + FODs
  SHELLS=$(mrinfo "$DWI_BC" -shell_bvalues)
  NONZERO=$(echo "$SHELLS" | tr ' ' '\n' | awk '$1>50 {print $1}' | sort -u | wc -l)
  if [[ "$NONZERO" -ge 2 ]]; then
    dwi2response dhollander "$DWI_BC" "$DWI_DIR/wm.txt" "$DWI_DIR/gm.txt" "$DWI_DIR/csf.txt" -mask "$DWI_DIR/mask.mif" -force
    dwi2fod msmt_csd "$DWI_BC" "$DWI_DIR/wm.txt" "$DWI_DIR/wmfod.mif" "$DWI_DIR/gm.txt" "$DWI_DIR/gm.mif" "$DWI_DIR/csf.txt" "$DWI_DIR/csf.mif" -mask "$DWI_DIR/mask.mif" -force
    mtnormalise "$DWI_DIR/wmfod.mif" "$DWI_DIR/wmfod_norm.mif" "$DWI_DIR/gm.mif" "$DWI_DIR/gm_norm.mif" "$DWI_DIR/csf.mif" "$DWI_DIR/csf_norm.mif" -mask "$DWI_DIR/mask.mif" -force
    FOD_IMG="$DWI_DIR/wmfod_norm.mif"
  else
    dwi2response tournier "$DWI_BC" "$DWI_DIR/wm.txt" -mask "$DWI_DIR/mask.mif" -force
    dwi2fod csd "$DWI_BC" "$DWI_DIR/wm.txt" "$DWI_DIR/wmfod.mif" -mask "$DWI_DIR/mask.mif" -force
    FOD_IMG="$DWI_DIR/wmfod.mif"
  fi

  # Tractography (10M)
  tckgen "$FOD_IMG" "$DWI_DIR/tracks_10M.tck" -algorithm iFOD2 -seed_dynamic "$FOD_IMG" -select 10000000 -mask "$DWI_DIR/mask.mif" -cutoff 0.06 -force

  # SIFT2
  tcksift2 "$DWI_DIR/tracks_10M.tck" "$FOD_IMG" "$DWI_DIR/sift2_weights.txt" -force || true

  # TDI + stats
  tckmap "$DWI_DIR/tracks_10M.tck" "$DWI_DIR/tdi.mif" -template "$DWI_BC" -force
  mrconvert "$DWI_DIR/tdi.mif" "$DWI_DIR/tdi.nii.gz" -force
  tckstats "$DWI_DIR/tracks_10M.tck" | tee "$DWI_DIR/track_stats.txt"

  echo "[DONE] $SUBJ_ID"
done

echo "======================================================="
echo "[ALL DONE] ."