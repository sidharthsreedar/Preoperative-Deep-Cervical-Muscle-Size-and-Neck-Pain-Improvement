"""
extract_mscc_v3.py
==================
Corrected MSCC for sagittal MRI where:
  label 77 = spinal cord (tissue only)
  label 91 = spinal canal CSF space (donut around cord)

Total canal space = cord + CSF, so:
  occupation_ratio = AP_cord / (AP_cord + AP_canal_CSF)

MSCC = max occupation_ratio across all S-I positions in the middle sagittal slice.

This matches the standard Miyanji (2007) definition adapted for software segmentations
where cord and CSF are separate labels.

USAGE
-----
    python extract_mscc_v3.py --inspect C:/path/to/TRASAG/1_cord.nii.gz
    python extract_mscc_v3.py --trasag C:/path/to/TRASAG --out mscc_v3.csv
"""

import argparse, os, sys, re
import numpy as np
import pandas as pd
import nibabel as nib

CORD_LABEL  = 77    # spinal cord tissue
CANAL_LABEL = 91    # CSF / canal space (excludes cord)
COMPRESSION_THRESHOLD = 0.67   # clinical cutoff for significant compression


def extract_one(path):
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    vox  = np.abs(img.header.get_zooms())   # (AP_mm, SI_mm, sag_mm)

    cord_mask  = (data == CORD_LABEL)
    canal_mask = (data == CANAL_LABEL)   # CSF only

    if cord_mask.sum() == 0:
        return {"MSCC": np.nan, "notes": "no cord label found"}

    # Use middle sagittal slice (axis 2)
    n_sag = data.shape[2]
    mid   = n_sag // 2
    sag_range = range(max(0, mid-1), min(n_sag, mid+2))

    all_ratios, all_cord_ap, all_total_canal_ap = [], [], []

    for s in sag_range:
        cord_sl  = cord_mask[:, :, s]    # shape: (AP, SI)
        canal_sl = canal_mask[:, :, s]   # CSF only

        n_si = cord_sl.shape[1]
        for row in range(n_si):
            ap_cord  = int(cord_sl[:, row].sum())
            ap_csf   = int(canal_sl[:, row].sum())
            ap_total = ap_cord + ap_csf   # total canal = cord + CSF

            if ap_total < 3:   # skip empty rows
                continue

            ratio = ap_cord / ap_total
            all_ratios.append(ratio)
            all_cord_ap.append(ap_cord * vox[0])
            all_total_canal_ap.append(ap_total * vox[0])

    if not all_ratios:
        return {"MSCC": np.nan, "notes": "no valid S-I rows found"}

    ratios        = np.array(all_ratios)
    cord_aps      = np.array(all_cord_ap)
    canal_aps     = np.array(all_total_canal_ap)

    cord_vol  = cord_mask.sum()  * vox[0] * vox[1] * vox[2]
    csf_vol   = canal_mask.sum() * vox[0] * vox[1] * vox[2]
    total_canal_vol = cord_vol + csf_vol

    return {
        "MSCC":                   float(np.max(ratios)),
        "mean_occupation_ratio":  float(np.mean(ratios)),
        "n_compressed_rows":      int((ratios > COMPRESSION_THRESHOLD).sum()),
        "min_canal_AP_mm":        float(np.min(canal_aps)),
        "min_cord_AP_mm":         float(np.min(cord_aps[cord_aps > 0])) if (cord_aps>0).any() else np.nan,
        "cord_volume_mm3":        float(cord_vol),
        "total_canal_volume_mm3": float(total_canal_vol),
        "global_occupation_ratio":float(cord_vol / total_canal_vol) if total_canal_vol > 0 else np.nan,
        "n_rows_analyzed":        len(ratios),
        "notes":                  "",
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
    print(f"\nLabel inventory:")
    for lbl, cnt in zip(unique, counts):
        if lbl == 0: continue
        tag = " <- CORD (tissue)" if lbl==CORD_LABEL else (" <- CANAL CSF" if lbl==CANAL_LABEL else "")
        print(f"  label {int(lbl):3d}: {int(cnt):7d} voxels  {cnt*vox_vol:9.1f} mm3{tag}")
    result = extract_one(path)
    print(f"\nMSCC (max cord/total-canal per S-I row): {result.get('MSCC',np.nan):.3f}")
    print(f"Mean occupation ratio:                   {result.get('mean_occupation_ratio',np.nan):.3f}")
    print(f"Global occupation (vol-based):           {result.get('global_occupation_ratio',np.nan):.3f}")
    print(f"Min canal AP diameter:                   {result.get('min_canal_AP_mm',np.nan):.2f} mm")
    print(f"N compressed rows (>{COMPRESSION_THRESHOLD}):              {result.get('n_compressed_rows',0)}")
    print("="*60)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trasag",  help="TRASAG folder")
    ap.add_argument("--out",     default="mscc_v3.csv")
    ap.add_argument("--inspect", help="Inspect single file")
    args = ap.parse_args()

    if args.inspect:
        inspect_mode(args.inspect)
        sys.exit(0)

    if not args.trasag:
        print("ERROR: provide --trasag or --inspect"); sys.exit(1)

    files = [f for f in os.listdir(args.trasag)
             if re.match(r'^\d+_cord\.nii(\.gz)?$', f)]

    def get_id(fname):
        m = re.match(r'^(\d+)_cord', fname)
        return int(m.group(1)) if m else None

    files = sorted([(f, get_id(f)) for f in files], key=lambda x: x[1])
    print(f"Found {len(files)} _cord files to process")

    rows = []
    for i, (fname, pid) in enumerate(files):
        fpath = os.path.join(args.trasag, fname)
        try:
            metrics = extract_one(fpath)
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
            "min_canal_AP_mm","min_cord_AP_mm","cord_volume_mm3",
            "total_canal_volume_mm3","global_occupation_ratio","n_rows_analyzed","notes"]
    df = df.reindex(columns=[c for c in cols if c in df.columns])
    df.to_csv(args.out, index=False)
    print(f"\nSaved -> {args.out}")
    print(f"Success: {df['MSCC'].notna().sum()}/{len(df)}")
    print(f"MSCC  mean={df['MSCC'].mean():.3f}  min={df['MSCC'].min():.3f}  max={df['MSCC'].max():.3f}")

if __name__ == "__main__":
    main()
