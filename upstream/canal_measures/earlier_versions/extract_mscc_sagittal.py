"""
extract_mscc_sagittal.py
========================
Corrected MSCC extraction for SAGITTAL MRI segmentations.

The _cord.nii.gz files are sagittal acquisitions: shape (432, 432, 10)
where axis 2 = 10 sagittal planes, and the cord runs along axis 1 (S-I direction).

MSCC in sagittal MRI is computed per row (S-I position) as:
    AP_cord_diameter / AP_canal_diameter

where AP diameter = number of voxels in that row along the A-P axis (axis 0).

This matches the standard radiological definition used in Miyanji et al. 2007
and subsequent DCM literature.

USAGE
-----
    python extract_mscc_sagittal.py --trasag C:/path/to/TRASAG --out mscc_results.csv
    python extract_mscc_sagittal.py --inspect C:/path/to/TRASAG/1_cord.nii.gz
"""

import argparse, os, sys, re
import numpy as np
import pandas as pd
import nibabel as nib

CORD_LABEL  = 77
CANAL_LABEL = 91
COMPRESSION_THRESHOLD = 0.67   # standard clinical cutoff


def extract_mscc_sagittal(path):
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    vox  = np.abs(img.header.get_zooms())   # (x, y, z) mm  = (AP, SI, sagittal-plane)

    cord_mask  = (data == CORD_LABEL)
    canal_mask = (data == CANAL_LABEL)

    if cord_mask.sum() == 0 or canal_mask.sum() == 0:
        return {"MSCC": np.nan, "notes": f"missing label (cord={cord_mask.sum()}, canal={canal_mask.sum()})"}

    # Use the middle sagittal slice (most informative, least partial volume)
    n_sag = data.shape[2]
    mid   = n_sag // 2
    # Take middle 3 slices and average to reduce noise
    sag_slices = range(max(0, mid-1), min(n_sag, mid+2))

    all_ratios, all_canal_ap = [], []

    for s in sag_slices:
        cord_sl  = cord_mask[:, :, s]    # shape (AP, SI)
        canal_sl = canal_mask[:, :, s]

        n_si = cord_sl.shape[1]
        for row in range(n_si):
            ap_cord  = cord_sl[:, row].sum()
            ap_canal = canal_sl[:, row].sum()
            if ap_canal < 2:
                continue
            ratio = ap_cord / ap_canal
            all_ratios.append(ratio)
            all_canal_ap.append(ap_canal * vox[0])   # convert to mm

    if not all_ratios:
        return {"MSCC": np.nan, "notes": "no valid rows"}

    ratios    = np.array(all_ratios)
    canal_aps = np.array(all_canal_ap)

    cord_vol  = cord_mask.sum() * vox[0] * vox[1] * vox[2]
    canal_vol = canal_mask.sum() * vox[0] * vox[1] * vox[2]

    return {
        "MSCC":                  float(np.max(ratios)),
        "mean_occupation_ratio": float(np.mean(ratios)),
        "n_compressed_rows":     int((ratios > COMPRESSION_THRESHOLD).sum()),
        "min_canal_AP_mm":       float(np.min(canal_aps)),
        "mean_canal_AP_mm":      float(np.mean(canal_aps)),
        "cord_volume_mm3":       float(cord_vol),
        "canal_volume_mm3":      float(canal_vol),
        "vol_ratio":             float(cord_vol / canal_vol) if canal_vol > 0 else np.nan,
        "n_rows_analyzed":       len(ratios),
        "notes":                 "",
    }


def inspect_mode(path):
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    vox  = np.abs(img.header.get_zooms())
    unique, counts = np.unique(data, return_counts=True)
    vox_vol = vox[0]*vox[1]*vox[2]
    print(f"\n{'='*60}")
    print(f"File : {path}")
    print(f"Shape: {data.shape}   Voxel: {vox[0]:.3f} x {vox[1]:.3f} x {vox[2]:.3f} mm")
    print(f"Interpretation: axis0=AP({data.shape[0]*vox[0]:.0f}mm), "
          f"axis1=SI({data.shape[1]*vox[1]:.0f}mm), "
          f"axis2=sagittal planes({data.shape[2]} slices)")
    print(f"\nLabel inventory:")
    print(f"  {'Label':>8}  {'Voxels':>10}  {'Vol (mm3)':>12}")
    for lbl, cnt in zip(unique, counts):
        if lbl == 0: continue
        tag = " <- CORD" if lbl==CORD_LABEL else (" <- CANAL" if lbl==CANAL_LABEL else "")
        print(f"  {int(lbl):>8}  {int(cnt):>10}  {cnt*vox_vol:>12.1f}{tag}")

    # Quick test on middle slice
    result = extract_mscc_sagittal(path)
    print(f"\nMSCC (sagittal AP method): {result.get('MSCC','?'):.3f}")
    print(f"Vol ratio (cord/canal):    {result.get('vol_ratio','?'):.3f}")
    print(f"Min canal AP diameter:     {result.get('min_canal_AP_mm','?'):.2f} mm")
    print("="*60)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trasag",  help="TRASAG folder path")
    ap.add_argument("--out",     default="mscc_results.csv")
    ap.add_argument("--inspect", help="Inspect a single file")
    args = ap.parse_args()

    if args.inspect:
        inspect_mode(args.inspect)
        sys.exit(0)

    if not args.trasag:
        print("ERROR: provide --trasag or --inspect"); sys.exit(1)

    # Only process _cord.nii.gz files with plain integer IDs
    files = [f for f in os.listdir(args.trasag)
             if f.endswith("_cord.nii.gz") or f.endswith("_cord.nii")]
    # Filter to plain integer IDs only (no duplicates like 1(1))
    def get_id(fname):
        stem = re.sub(r'_cord\.nii(\.gz)?$', '', fname)
        try: return int(stem)
        except: return None

    files = [(f, get_id(f)) for f in files]
    files = [(f, pid) for f, pid in files if pid is not None]
    files.sort(key=lambda x: x[1])
    print(f"Found {len(files)} valid _cord.nii.gz files")

    rows = []
    for i, (fname, pid) in enumerate(files):
        fpath = os.path.join(args.trasag, fname)
        try:
            metrics = extract_mscc_sagittal(fpath)
            metrics["ID"] = pid
            rows.append(metrics)
            mscc = metrics.get("MSCC", np.nan)
            status = f"MSCC={mscc:.3f}" if not np.isnan(mscc) else "FAILED"
            print(f"[{i+1:3d}/{len(files)}] {fname:25s}  {status}")
        except Exception as e:
            rows.append({"ID": pid, "MSCC": np.nan, "notes": str(e)})
            print(f"[{i+1:3d}/{len(files)}] {fname:25s}  ERROR: {e}")

    df = pd.DataFrame(rows)
    cols = ["ID","MSCC","mean_occupation_ratio","n_compressed_rows",
            "min_canal_AP_mm","mean_canal_AP_mm","cord_volume_mm3",
            "canal_volume_mm3","vol_ratio","n_rows_analyzed","notes"]
    df = df.reindex(columns=[c for c in cols if c in df.columns])
    df.to_csv(args.out, index=False)
    print(f"\nSaved {len(df)} rows -> {args.out}")
    print(f"Successful: {df['MSCC'].notna().sum()}/{len(df)}")
    print(f"MSCC range: {df['MSCC'].min():.3f} - {df['MSCC'].max():.3f}")
    print(f"MSCC mean:  {df['MSCC'].mean():.3f}")

if __name__ == "__main__":
    main()
