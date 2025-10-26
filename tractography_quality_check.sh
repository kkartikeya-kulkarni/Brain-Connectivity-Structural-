#!/usr/bin/env bash
# ============================================================================
# qc.sh  (Dataset-agnostic / BIDS-friendly)
# Purpose : This script uses Mrtrix3 to open the Tractography files and overlay them onto a T1 weighted image and save it as a image.
# Author  : Kulkarni Kartikeya

# USAGE
#   bash qc.sh \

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

#  ORIGINAL LOGIC 


set -euo pipefail

ROOT="F:/Dallas_Data"

# New output folder (separate from the old T1 QC folder)
OUTDIR="$ROOT/quality check FA"   # keep quotes; there's a space
mkdir -p "$OUTDIR"

LOGCSV="$OUTDIR/qc_fa_overlay_log.csv"
echo "Subject,Status,FA,TCK,FinalPNG" > "$LOGCSV"

# Optional: clamp FA display range (uncomment to use)
# FA_MIN=0.0
# FA_MAX=0.5

process_subject () {
  local SUB="$1"
  local SID; SID=$(basename "$SUB")
  local FINAL="$OUTDIR/${SID}_ORTHO.png"

  # Only skip if THIS FA-run output already exists in the NEW folder
  if [[ -f "$FINAL" ]]; then
    echo "[SKIP] $SID — FA QC already in $OUTDIR"
    echo "$SID,already_done,,,${FINAL}" >> "$LOGCSV"
    return
  fi

  # ---- Find FA in dwi/ ----
  local FA=""
  for cand in \
      "$SUB/dwi/fa.nii.gz" \
      "$SUB/dwi/fa.nii" \
      "$SUB/dwi/fa.mif" \
      "$SUB/dwi/dtifit_FA.nii.gz" \
      "$SUB/dwi/dtifit_FA.nii" \
      "$SUB/dwi/"*FA*.nii.gz \
      "$SUB/dwi/"*FA*.nii \
      "$SUB/dwi/"*FA*.mif
  do
    [[ -f "$cand" ]] && { FA="$cand"; break; }
  done
  if [[ -z "$FA" ]]; then
    echo "[MISS] $SID — no FA found under $SUB/dwi/"
    echo "$SID,no_FA,,," >> "$LOGCSV"
    return
  fi

  # ---- Find TCK (prefer tracks_10M.tck; else first *.tck) ----
  local TCK="$SUB/dwi/tracks_10M.tck"
  if [[ ! -f "$TCK" ]]; then
    TCK=$(find "$SUB/dwi" -maxdepth 1 -type f -iname "*.tck" | head -n 1 || true)
  fi
  if [[ -z "$TCK" ]]; then
    echo "[MISS] $SID — no .tck in $SUB/dwi/"
    echo "$SID,no_TCK,${FA},," >> "$LOGCSV"
    return
  fi

  echo "[RUN ] $SID"
  echo "       FA : $FA"
  echo "       TCK: $TCK"

  # Build mrview command: FA as background, TCK overlaid (orientation colouring)
  base=(mrview "$FA" -noannotations -size 1000,1000 -reset -tractography.load "$TCK")

  # Optional: FA intensity range
  # base+=(-intensity_range "${FA_MIN:-0}" "${FA_MAX:-1}")

  # Optional: fixed camera (Tools → Save view → my_view.json)
  # base+=(-load_view "F:/Dallas_Data/my_view.json")

  # Capture sagittal / coronal / axial to the NEW folder
  "${base[@]}" -plane 0 -capture.folder "$OUTDIR" -capture.prefix "${SID}_sag" -capture.grab -exit >/dev/null 2>&1 || true
  "${base[@]}" -plane 1 -capture.folder "$OUTDIR" -capture.prefix "${SID}_cor" -capture.grab -exit >/dev/null 2>&1 || true
  "${base[@]}" -plane 2 -capture.folder "$OUTDIR" -capture.prefix "${SID}_axi" -capture.grab -exit >/dev/null 2>&1 || true

  local SAG="$OUTDIR/${SID}_sag0000.png"
  local COR="$OUTDIR/${SID}_cor0000.png"
  local AXI="$OUTDIR/${SID}_axi0000.png"

  # Stitch into one ORTHO panel (if ImageMagick is available)
  if command -v montage >/dev/null 2>&1 && [[ -f "$SAG" && -f "$COR" && -f "$AXI" ]]; then
    montage "$SAG" "$COR" "$AXI" -tile 3x1 -geometry +6+6 "$FINAL"
    echo "[OK  ] $SID → $FINAL"
    echo "$SID,done,${FA},${TCK},${FINAL}" >> "$LOGCSV"
  else
    echo "[OK  ] $SID → planes only (install ImageMagick for montage)"
    echo "$SID,planes_only,${FA},${TCK}," >> "$LOGCSV"
  fi
}

export -f process_subject

# Robust subject discovery (includes sub-12, sub-101, sub-110, sub-0007, etc.)
find "$ROOT" -maxdepth 1 -type d -iname "sub-*" | sort -f | while read -r SUB; do
  [[ -d "$SUB" ]] || continue
  process_subject "$SUB"
done

echo "Done. Images in: $OUTDIR"
echo "Run log saved to: $LOGCSV"