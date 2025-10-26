#!/usr/bin/env python3
"""
metrics_dallas.py (Dataset-agnostic / BIDS-friendly)
Purpose : This script extracts the structural metrics and saves it as .csv file
Author  : Kulkarni Kartikeya

USAGE
-----
python metrics_dallas.py --root /path/to/dataset [--subjects sub-01 sub-02] [--glob "sub-*/ses-*"]



import os, sys, argparse, glob, textwrap, pathlib

def discover_subjects(root: str, sub_glob: str, subjects=None):
    """Return list of subject/session strings like 'sub-XX/ses-YY'."""
    if subjects:
        return subjects
    paths = sorted(pathlib.Path(root).glob(sub_glob))
    entries = []
    for p in paths:
        if p.is_dir() and p.name.startswith('ses-') and p.parent.name.startswith('sub-'):
            entries.append(f"{p.parent.name}/{p.name}")
    return entries

def parse_args():
    ap = argparse.ArgumentParser(description="Dataset-agnostic runner with BIDS-like discovery.")
    ap.add_argument('--root', required=True, help='Dataset root (BIDS-like)')
    ap.add_argument('--glob', default='sub-*/ses-*', help='Subject/session glob (default: sub-*/ses-*)')
    ap.add_argument('--subjects', nargs='*', help='Explicit subject IDs (e.g., sub-01 sub-02)')
    return ap.parse_args()

def main():
    args = parse_args()
    root = args.root
    subjects = discover_subjects(root, args.glob, args.subjects)
    print(f"[INFO] ROOT={root}")
    print(f"[INFO] Discovered {len(subjects)} subject-session entries.")

    # ORIGINAL SCRIPT 

import os
import re
import csv
import glob
import numpy as np
import nibabel as nib
from nibabel.streamlines import load as load_any_trk_tck
from dipy.tracking.streamline import length as sl_length, transform_streamlines

# ===================== CONFIG =====================
root_dir   = r"F:/Dallas_Data"  # Dallas dataset root
output_csv = os.path.join(root_dir, "WMFN_structural_metrics.csv")
GAMMA      = 0.6 # This is a value which acts as a weighting factor while calculating edge weight


def find_fa_path(subj_path):
    dwi_dir = os.path.join(subj_path, "dwi")
    candidates = [
        os.path.join(dwi_dir, "fa.nii.gz"),
        os.path.join(subj_path, "derivatives", "dwi", "fa.nii.gz"),
        os.path.join(subj_path, "mrtrix", "fa.nii.gz"),
    ]
    for p in candidates:
        if os.path.exists(p):
            return p
    for root, _, files in os.walk(subj_path):
        if "fa.nii.gz" in files:
            return os.path.join(root, "fa.nii.gz")
    return None

def find_tract_dir(subj_path):
    dwi_dir = os.path.join(subj_path, "dwi")
    preferred = os.path.join(dwi_dir, "tracts_per_pair", "trk_files")
    fallback  = os.path.join(dwi_dir, "tracts_per_pair")
    if os.path.isdir(preferred):
        return preferred
    if os.path.isdir(fallback):
        return fallback
    return None

def find_roi_dir(subj_path):
    dwi_dir = os.path.join(subj_path, "dwi")
    for p in [
        os.path.join(dwi_dir, "xfm", "registered_WMFN_to_DWI"),
        os.path.join(subj_path, "xfm", "registered_WMFN_to_DWI"),
    ]:
        if os.path.isdir(p):
            return p
    return None

def load_mask_voxel_count(mask_path):
    try:
        img = nib.load(mask_path)
        data = img.get_fdata()
        return int(np.count_nonzero(np.isfinite(data) & (data > 0)))
    except Exception:
        return None

def guess_roi_indices_from_name(filename):
    name = filename.lower()
    hits = re.findall(r'wmfn(\d+)_', name)
    if len(hits) >= 2:
        try:
            return int(hits[0]), int(hits[1])
        except ValueError:
            pass
    m = re.search(r'(\d+)\s*(?:to|_|-)\s*(\d+)', name)
    if m:
        try:
            return int(m.group(1)), int(m.group(2))
        except ValueError:
            pass
    anynums = re.findall(r'(\d+)', name)
    if len(anynums) >= 2:
        try:
            return int(anynums[0]), int(anynums[1])
        except ValueError:
            pass
    return None, None

def find_any_wmfn_mask(roi_dir, idx):
    patterns = [
        f"wmfn{idx}_l_inDWI.nii.gz",
        f"wmfn{idx}_r_inDWI.nii.gz",
        f"wmfn_{idx}_l_inDWI.nii.gz",
        f"wmfn_{idx}_r_inDWI.nii.gz",
        f"*wmfn{idx}*_inDWI.nii.gz",
        f"*wmfn_{idx}*_inDWI.nii.gz",
    ]
    for pat in patterns:
        matches = glob.glob(os.path.join(roi_dir, pat))
        if matches:
            return matches[0]
    return None

# CSV header (no UniqueVoxels_Track)
results = [(
    "Subject", "Tract_File",
    "Streamline_Count", "Mean_Length_mm", "Mean_FA",
    "Vi_vox", "Vj_vox",
    "EdgeWeight_no_gamma",
    f"EdgeWeight_gamma_{GAMMA:.3f}",
    f"EdgeWeight_gammaViVj_{GAMMA:.3f}"
)]

for subject_id in sorted(os.listdir(root_dir)):
    subj_path = os.path.join(root_dir, subject_id)
    if not (os.path.isdir(subj_path) and subject_id.startswith("sub-")):
        continue

    trk_dir = find_tract_dir(subj_path)
    fa_path = find_fa_path(subj_path)
    roi_dir = find_roi_dir(subj_path)

    if not trk_dir or not fa_path:
        print(f" Skipping {subject_id} — missing {'tracts' if not trk_dir else 'FA'}")
        continue

    try:
        fa_img = nib.load(fa_path)
        fa_data = fa_img.get_fdata()
        affine = fa_img.affine
    except Exception as e:
        print(f" Skipping {subject_id} — error loading FA ({e})")
        continue

    tract_files = [f for f in sorted(os.listdir(trk_dir)) if f.lower().endswith((".trk", ".tck"))]
    if not tract_files:
        print(f" Skipping {subject_id} — no .trk/.tck found in {os.path.relpath(trk_dir, subj_path)}")
        continue

    print(f"→ {subject_id}: {len(tract_files)} tract files from {os.path.relpath(trk_dir, subj_path)}")

    inv_aff = np.linalg.inv(affine)
    sx, sy, sz = fa_data.shape

    for tract_file in tract_files:
        tract_file_path = os.path.join(trk_dir, tract_file)

        try:
            tg = load_any_trk_tck(tract_file_path)
            streamlines = list(tg.streamlines)
        except Exception as e:
            print(f"  Error loading {tract_file}: {e}")
            continue

        if len(streamlines) == 0:
            results.append((subject_id, tract_file, 0, 0.0, 0.0, "", "",
                            0.0, 0.0, "" ))
            continue

        count = len(streamlines)
        try:
            lengths = list(sl_length(streamlines))
            mean_len = float(np.mean(lengths)) if lengths else 0.0
        except Exception:
            mean_len = 0.0

        moved_streamlines = list(transform_streamlines(streamlines, inv_aff))

        fa_vals = []
        for sl in moved_streamlines:
            if sl.size == 0:
                continue
            idx = np.round(sl).astype(np.int64)
            idx[:, 0] = np.clip(idx[:, 0], 0, sx - 1)
            idx[:, 1] = np.clip(idx[:, 1], 0, sy - 1)
            idx[:, 2] = np.clip(idx[:, 2], 0, sz - 1)
            vals = fa_data[idx[:, 0], idx[:, 1], idx[:, 2]]
            vals = vals[np.isfinite(vals) & (vals > 0)]
            if vals.size:
                fa_vals.extend(vals.tolist())

        mean_fa = float(np.mean(fa_vals)) if fa_vals else 0.0

        # Vi / Vj (ROI sizes in voxels; best-effort from filename + ROI dir)
        Vi = Vj = ""
        i_idx, j_idx = guess_roi_indices_from_name(tract_file)
        if (i_idx is not None) and (j_idx is not None) and roi_dir:
            mask_i = find_any_wmfn_mask(roi_dir, i_idx)
            mask_j = find_any_wmfn_mask(roi_dir, j_idx)
            if mask_i:
                vic = load_mask_voxel_count(mask_i)
                Vi = vic if vic is not None else ""
            if mask_j:
                vjc = load_mask_voxel_count(mask_j)
                Vj = vjc if vjc is not None else ""

        edge_weight_no_gamma = float(mean_fa * count)
        edge_weight_gamma    = float(mean_fa * (count ** GAMMA))

        if isinstance(Vi, int) and isinstance(Vj, int) and Vi > 0 and Vj > 0:
            edge_weight_gammaViVj = float(mean_fa * (count / ((Vi * Vj) ** GAMMA)))
        else:
            edge_weight_gammaViVj = ""

        results.append((
            subject_id, tract_file,
            count, mean_len, mean_fa,
            Vi, Vj,
            edge_weight_no_gamma, edge_weight_gamma, edge_weight_gammaViVj
        ))

os.makedirs(os.path.dirname(output_csv), exist_ok=True)
with open(output_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerows(results)

print(f"\nDone! Results saved to: {output_csv}")


# -----------------------------------------------------------------------
# Optional: Provide a CLI by wrapping code in main() and using argparse.
# def main():
#     ...
#
# if __name__ == "__main__":
#     main()

# ------------------------- END ORIGINAL LOGIC -------------------------

if __name__ == "__main__":
    main()
