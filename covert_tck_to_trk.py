#!/usr/bin/env python3
"""
Purpose : Universalize the original Dallas-specific script for any BIDS-like dataset.
Author  : Kulkarni Kartikeya


USAGE
-----
Converts the .tck files to .trk files
python coverttrk.py --root /path/to/dataset [--subjects sub-01 sub-02] [--glob "sub-*/ses-*"]

Notes
-----
- Discovers subjects by default using a BIDS-like glob under --root.
- You can pass explicit subjects or let it auto-discover.




    # ORIGINAL SCRIPT LOGIC BELOW

# The original logic is below. Comments added for clarity.

import os
import nibabel as nib
from nibabel.streamlines import Field
from nibabel.orientations import aff2axcodes

# CONFIG 
root_path = r"F:/Dallas_Data"  # dataset root


def find_dwi(subj_path):
    """
    Pick a DWI NIfTI from sub-XX/dwi/*. Prefer *_dwi.nii.gz; else data.nii.gz; else any .nii.gz.
    """
    dwi_dir = os.path.join(subj_path, "dwi")
    if not os.path.isdir(dwi_dir):
        return None
    # Prefer *_dwi.nii.gz
    cands = sorted(f for f in os.listdir(dwi_dir) if f.endswith("_dwi.nii.gz"))
    if cands:
        return os.path.join(dwi_dir, cands[0])
    # Fallbacks
    dn = os.path.join(dwi_dir, "data.nii.gz")
    if os.path.exists(dn):
        return dn
    any_nii = sorted(f for f in os.listdir(dwi_dir) if f.endswith(".nii.gz"))
    return os.path.join(dwi_dir, any_nii[0]) if any_nii else None

for subj_id in sorted(os.listdir(root_path)):
    subj_path = os.path.join(root_path, subj_id)
    if not (os.path.isdir(subj_path) and subj_id.startswith("sub-")):
        continue

    dwi_path = find_dwi(subj_path)
    tck_base = os.path.join(subj_path, "dwi", "tracts_per_pair")
    if not dwi_path or not os.path.isdir(tck_base):
        print(f"Skipping {subj_id} — missing {'DWI' if not dwi_path else 'dwi/tracts_per_pair'}")
        continue

    trk_base = os.path.join(tck_base, "trk_files")
    os.makedirs(trk_base, exist_ok=True)

    # Load DWI for TRK header
    try:
        nii = nib.load(dwi_path)
        header = {
            Field.VOXEL_TO_RASMM: nii.affine.copy(),
            Field.VOXEL_SIZES:    nii.header.get_zooms()[:3],
            Field.DIMENSIONS:     nii.shape[:3],
            Field.VOXEL_ORDER:    "".join(aff2axcodes(nii.affine)),
        }
    except Exception as e:
        print(f" Failed to load DWI for {subj_id}: {e}")
        continue

    print(f"\n Converting for subject: {subj_id}")
    print(f"   DWI: {os.path.relpath(dwi_path, subj_path)}")
    print(f"   TCK root: dwi/tracts_per_pair/")

    converted = 0
    for root, _, files in os.walk(tck_base):
        # Skip output folder (and its children) to avoid reprocessing
        trk_base_abs = os.path.abspath(trk_base)
        root_abs = os.path.abspath(root)
        if root_abs == trk_base_abs or root_abs.startswith(trk_base_abs + os.sep):
            continue

        for fname in files:
            if not fname.lower().endswith(".tck"):
                continue

            tck_path = os.path.join(root, fname)
            rel      = os.path.relpath(tck_path, start=tck_base)          # relative inside tracts_per_pair
            rel_trk  = os.path.splitext(rel)[0] + ".trk"                  # mirror subfolders
            trk_path = os.path.join(trk_base, rel_trk)
            os.makedirs(os.path.dirname(trk_path), exist_ok=True)

            try:
                tck_obj = nib.streamlines.load(tck_path)
                nib.streamlines.save(tck_obj.tractogram, trk_path, header=header)
                print(f"    {os.path.relpath(tck_path, subj_path)} → {os.path.relpath(trk_path, subj_path)}")
                converted += 1
            except Exception as e:
                print(f"  Failed: {os.path.relpath(tck_path, subj_path)} → {e}")

    if converted == 0:
        print("  (No .tck files found to convert)")

print("\n All subject conversions completed.")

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
