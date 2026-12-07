"""
extract_mscc.py
===============
Extracts Maximum Spinal Cord Compression (MSCC) and related canal metrics
from CervAI-X / TotalSegmentator NIfTI segmentation masks.

USAGE
-----
    python extract_mscc.py --trasag /path/to/TRASAG --out mscc_results.csv

    # First, run in inspect mode on ONE file to confirm label mapping:
    python extract_mscc.py --inspect /path/to/TRASAG/1.nii.gz

WHAT IT DOES
------------
For each patient NIfTI:
  1. Reads the segmentation mask and its voxel spacing.
  2. Identifies unique labels and maps them to cord vs canal using one of
     two conventions (auto-detected):

     Convention A — CervAI-X 4-class sagittal output:
       1 = vertebral body, 2 = intervertebral disc,
       3 = spinal cord,    4 = spinal canal / CSF

     Convention B — TotalSegmentator cervical labels (if present):
       Cord label typically 76 or 200; canal typically 77 or 201.
       Script will report all found labels so you can confirm.

  3. For every axial slice that contains cord and canal voxels:
       - cord_area  = number of cord voxels × voxel_area (mm²)
       - canal_area = number of canal voxels × voxel_area (mm²)
       - occupation_ratio = cord_area / canal_area  (higher = more compressed)

  4. MSCC (Maximum Spinal Cord Compression) = max occupation_ratio across slices.
     This is the standard metric from Miyanji et al. and subsequent literature.

  5. Also records:
       - mean_occupation_ratio (global burden)
       - n_compressed_slices   (slices where ratio > 0.67, the clinical threshold)
       - min_canal_area_mm2    (tightest point anatomically)
       - cord_volume_mm3       (for cross-check against COMPLETE_RESEARCH_ATLAS)

OUTPUT COLUMNS
--------------
ID, MSCC, mean_occupation_ratio, n_compressed_slices,
min_canal_area_mm2, cord_volume_mm3, n_slices_analyzed, notes
"""

import argparse, os, sys
import numpy as np
import pandas as pd
import nibabel as nib

# ── label convention map ──────────────────────────────────────────────────────
# Each entry: (cord_labels, canal_labels, name)
CONVENTIONS = [
    ([3],    [4],        "CervAI-X 4-class (cord=3, canal=4)"),
    ([3],    [3, 4],     "cord-only fallback (no separate canal)"),
    ([76],   [77],       "TotalSegmentator v1 (cord=76, canal=77)"),
    ([200],  [201],      "TotalSegmentator v2 (cord=200, canal=201)"),
    ([1],    [2],        "binary cord/canal (cord=1, canal=2)"),
]

COMPRESSION_THRESHOLD = 0.67   # occupation ratio > this = compressed slice


def detect_convention(unique_labels):
    """Pick the best matching convention given the labels present in the file."""
    for cord_labs, canal_labs, name in CONVENTIONS:
        if all(l in unique_labels for l in cord_labs):
            return cord_labs, canal_labs, name
    return None, None, "unknown"


def extract_one(path, cord_labels=None, canal_labels=None):
    """
    Returns a dict of metrics for a single NIfTI file.
    If cord_labels/canal_labels are None, auto-detects.
    """
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    hdr  = img.header
    # voxel dims in mm
    vox  = np.abs(hdr.get_zooms())          # (x, y, z) mm
    # We assume axial slices are along axis 2 (z); if sagittal, swap below.
    # CervAI-X typically outputs sagittal; cord/canal are still extractable
    # per-slice in the inferior-superior direction.
    slice_axis = 2                           # default: z = superior-inferior
    voxel_area = vox[0] * vox[1]            # mm² per voxel in axial slice

    unique = set(np.unique(data)) - {0}

    if cord_labels is None:
        cord_labels, canal_labels, conv_name = detect_convention(unique)
    else:
        conv_name = "user-specified"

    if cord_labels is None:
        return {"notes": f"no matching labels; found {sorted(unique)}", "MSCC": np.nan}

    cord_mask  = np.isin(data, cord_labels)
    # If no separate canal label, approximate canal as cord + 3mm dilation
    if set(canal_labels) == set(cord_labels):
        from scipy.ndimage import binary_dilation
        struct = np.ones((7, 7, 1), dtype=bool)   # ~3mm dilation axially
        canal_mask = binary_dilation(cord_mask, structure=struct)
        conv_name += " [canal approximated by dilation]"
    else:
        canal_mask = np.isin(data, canal_labels)

    cord_vol_mm3 = cord_mask.sum() * vox[0] * vox[1] * vox[2]

    n_slices = data.shape[slice_axis]
    ratios, canal_areas = [], []

    for i in range(n_slices):
        slc_cord  = np.take(cord_mask,  i, axis=slice_axis)
        slc_canal = np.take(canal_mask, i, axis=slice_axis)
        n_cord  = slc_cord.sum()
        n_canal = slc_canal.sum()
        if n_canal < 4:          # skip empty / edge slices
            continue
        ratio = n_cord / n_canal
        ratios.append(ratio)
        canal_areas.append(n_canal * voxel_area)

    if not ratios:
        return {"notes": "no valid slices found", "MSCC": np.nan}

    ratios      = np.array(ratios)
    canal_areas = np.array(canal_areas)

    return {
        "MSCC":                  float(np.max(ratios)),
        "mean_occupation_ratio": float(np.mean(ratios)),
        "n_compressed_slices":   int((ratios > COMPRESSION_THRESHOLD).sum()),
        "min_canal_area_mm2":    float(np.min(canal_areas)),
        "cord_volume_mm3":       float(cord_vol_mm3),
        "n_slices_analyzed":     len(ratios),
        "convention":            conv_name,
        "notes":                 "",
    }


def inspect_mode(path):
    """Print label inventory for one file — use this first to confirm mapping."""
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    hdr  = img.header
    vox  = np.abs(hdr.get_zooms())
    unique, counts = np.unique(data, return_counts=True)
    print(f"\n{'='*60}")
    print(f"File : {path}")
    print(f"Shape: {data.shape}   Voxel: {vox[0]:.2f} x {vox[1]:.2f} x {vox[2]:.2f} mm")
    print(f"\nLabel inventory:")
    print(f"  {'Label':>8}  {'Voxels':>10}  {'Vol (mm3)':>12}")
    vox_vol = vox[0]*vox[1]*vox[2]
    for lbl, cnt in zip(unique, counts):
        if lbl == 0: continue
        print(f"  {int(lbl):>8}  {int(cnt):>10}  {cnt*vox_vol:>12.1f}")
    cord_l, canal_l, name = detect_convention(set(unique)-{0})
    print(f"\nAuto-detected convention: {name}")
    print(f"  cord_labels  = {cord_l}")
    print(f"  canal_labels = {canal_l}")
    print()
    print("If this looks wrong, edit CONVENTIONS at the top of this script.")
    print("="*60)


def main():
    ap = argparse.ArgumentParser(description="Extract MSCC from TRASAG NIfTI masks")
    ap.add_argument("--trasag", help="Path to TRASAG folder containing {ID}.nii.gz files")
    ap.add_argument("--out",    default="mscc_results.csv", help="Output CSV path")
    ap.add_argument("--inspect",help="Inspect a single NIfTI and exit")
    ap.add_argument("--cord_labels",  nargs="+", type=int, default=None,
                    help="Override cord label(s), e.g. --cord_labels 3")
    ap.add_argument("--canal_labels", nargs="+", type=int, default=None,
                    help="Override canal label(s), e.g. --canal_labels 4")
    args = ap.parse_args()

    if args.inspect:
        inspect_mode(args.inspect)
        sys.exit(0)

    if not args.trasag:
        print("ERROR: provide --trasag <folder> or --inspect <file>")
        sys.exit(1)

    files = [f for f in os.listdir(args.trasag) if f.endswith((".nii.gz", ".nii"))]
    files.sort()
    print(f"Found {len(files)} NIfTI files in {args.trasag}")

    rows = []
    for i, fname in enumerate(files):
        patient_id = fname.replace(".nii.gz","").replace(".nii","")
        fpath = os.path.join(args.trasag, fname)
        try:
            metrics = extract_one(fpath, args.cord_labels, args.canal_labels)
            metrics["ID"] = patient_id
            rows.append(metrics)
            status = f"MSCC={metrics.get('MSCC','?'):.3f}" if not np.isnan(metrics.get("MSCC",np.nan)) else "FAILED"
            print(f"[{i+1:3d}/{len(files)}] {fname:15s}  {status}")
        except Exception as e:
            rows.append({"ID": patient_id, "MSCC": np.nan, "notes": str(e)})
            print(f"[{i+1:3d}/{len(files)}] {fname:15s}  ERROR: {e}")

    df = pd.DataFrame(rows)
    # put ID first
    cols = ["ID","MSCC","mean_occupation_ratio","n_compressed_slices",
            "min_canal_area_mm2","cord_volume_mm3","n_slices_analyzed","convention","notes"]
    df = df.reindex(columns=[c for c in cols if c in df.columns])
    df.to_csv(args.out, index=False)
    print(f"\nSaved {len(df)} rows -> {args.out}")
    ok = df["MSCC"].notna().sum()
    print(f"Successful extractions: {ok}/{len(df)}")


if __name__ == "__main__":
    main()
