"""
extract_mscc_final4.py - configurable labels, handles pred folder naming
"""
import argparse, os, sys, re
import numpy as np, pandas as pd, nibabel as nib

COMPRESSION_THRESHOLD = 0.67

def extract_one(path, cord_label, canal_label):
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    vox  = np.abs(img.header.get_zooms())

    cord_mask  = (data == cord_label)
    canal_mask = (data == canal_label)
    if cord_mask.sum() == 0:
        return {"MSCC_p95": np.nan, "notes": f"no cord label {cord_label}"}

    # Find sagittal slice (axis 2) with most co-located cord+canal voxels
    best_slice, best_count = 0, 0
    for s in range(data.shape[2]):
        c = cord_mask[:, :, s].sum()
        k = canal_mask[:, :, s].sum()
        if c > 0 and k > 0 and (c + k) > best_count:
            best_count = c + k
            best_slice = s

    cord_sl  = cord_mask[:, :, best_slice]
    canal_sl = canal_mask[:, :, best_slice]

    # Iterate along axis 1 (AP direction, confirmed by debug_axes)
    ratios, canal_diams = [], []
    for ap in range(cord_sl.shape[1]):
        c = int(cord_sl[:, ap].sum())
        k = int(canal_sl[:, ap].sum())
        total = c + k
        if total < 3:
            continue
        ratios.append(c / total)
        canal_diams.append(total * vox[0])

    if not ratios:
        return {"MSCC_p95": np.nan, "notes": f"no valid AP positions in slice {best_slice}"}

    ratios = np.array(ratios)
    canal_diams = np.array(canal_diams)

    cord_vol  = cord_mask.sum()  * vox[0] * vox[1] * vox[2]
    csf_vol   = canal_mask.sum() * vox[0] * vox[1] * vox[2]
    total_vol = cord_vol + csf_vol

    return {
        "MSCC_p95":               float(np.percentile(ratios, 95)),
        "mean_occupation_ratio":  float(np.mean(ratios)),
        "n_compressed_positions": int((ratios > COMPRESSION_THRESHOLD).sum()),
        "min_canal_diam_mm":      float(np.min(canal_diams)),
        "mean_canal_diam_mm":     float(np.mean(canal_diams)),
        "cord_volume_mm3":        float(cord_vol),
        "total_canal_vol_mm3":    float(total_vol),
        "global_occupation_ratio":float(cord_vol / total_vol) if total_vol > 0 else np.nan,
        "best_sagittal_slice":    best_slice,
        "n_positions_analyzed":   len(ratios),
        "notes": "",
    }

def inspect_mode(path, cord_label, canal_label):
    img  = nib.load(path)
    data = np.asarray(img.dataobj, dtype=np.int16)
    vox  = np.abs(img.header.get_zooms())
    u, c = np.unique(data, return_counts=True)
    vv   = vox[0]*vox[1]*vox[2]
    print(f"\n{'='*58}")
    print(f"File: {path}")
    print(f"Shape: {data.shape}  Voxel: {vox[0]:.3f}x{vox[1]:.3f}x{vox[2]:.3f}mm")
    print("Label inventory:")
    for l,n in zip(u,c):
        if l==0: continue
        tag = " <- CORD" if l==cord_label else (" <- CANAL" if l==canal_label else "")
        print(f"  label {int(l):3d}: {int(n):7d} voxels  {n*vv:9.0f} mm3{tag}")
    r = extract_one(path, cord_label, canal_label)
    print(f"\nBest sagittal slice:   {r.get('best_sagittal_slice','?')}")
    print(f"MSCC_p95:              {r.get('MSCC_p95', np.nan):.3f}")
    print(f"Mean occupation:       {r.get('mean_occupation_ratio', np.nan):.3f}")
    print(f"Global occupation:     {r.get('global_occupation_ratio', np.nan):.3f}")
    print(f"Min canal diam:        {r.get('min_canal_diam_mm', np.nan):.2f} mm")
    print(f"N compressed (>0.67):  {r.get('n_compressed_positions', 0)}")
    print("="*58)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trasag")
    ap.add_argument("--out", default="mscc_final4.csv")
    ap.add_argument("--inspect")
    ap.add_argument("--cord_label",  type=int, default=10)
    ap.add_argument("--canal_label", type=int, default=11)
    args = ap.parse_args()

    if args.inspect:
        inspect_mode(args.inspect, args.cord_label, args.canal_label)
        sys.exit(0)
    if not args.trasag:
        print("ERROR: provide --trasag or --inspect"); sys.exit(1)

    # Match plain integer filenames: 1.nii.gz, 2.nii.gz, etc.
    files = [f for f in os.listdir(args.trasag)
             if re.match(r'^\d+\.nii(\.gz)?$', f)]
    files = sorted([(f, int(re.match(r'^(\d+)', f).group(1))) for f in files],
                   key=lambda x: x[1])
    print(f"Found {len(files)} files  (cord={args.cord_label}, canal={args.canal_label})")

    rows = []
    for i, (fname, pid) in enumerate(files):
        try:
            m = extract_one(os.path.join(args.trasag, fname), args.cord_label, args.canal_label)
            m["ID"] = pid; rows.append(m)
            print(f"[{i+1:3d}/{len(files)}] {fname:12s}  "
                  f"p95={m.get('MSCC_p95',np.nan):.3f}  "
                  f"mean={m.get('mean_occupation_ratio',np.nan):.3f}  "
                  f"global={m.get('global_occupation_ratio',np.nan):.3f}")
        except Exception as e:
            rows.append({"ID": pid, "MSCC_p95": np.nan, "notes": str(e)})
            print(f"[{i+1:3d}/{len(files)}] {fname:12s}  ERROR: {e}")

    df = pd.DataFrame(rows)
    cols = ["ID","MSCC_p95","mean_occupation_ratio","n_compressed_positions",
            "min_canal_diam_mm","mean_canal_diam_mm","cord_volume_mm3",
            "total_canal_vol_mm3","global_occupation_ratio","best_sagittal_slice",
            "n_positions_analyzed","notes"]
    df = df.reindex(columns=[c for c in cols if c in df.columns])
    df.to_csv(args.out, index=False)
    ok = df['MSCC_p95'].notna()
    print(f"\nSaved -> {args.out}   Success: {ok.sum()}/{len(df)}")
    print(f"mean_occupation   mean={df.loc[ok,'mean_occupation_ratio'].mean():.3f}  min={df.loc[ok,'mean_occupation_ratio'].min():.3f}  max={df.loc[ok,'mean_occupation_ratio'].max():.3f}")
    print(f"global_occupation mean={df.loc[ok,'global_occupation_ratio'].mean():.3f}  min={df.loc[ok,'global_occupation_ratio'].min():.3f}  max={df.loc[ok,'global_occupation_ratio'].max():.3f}")

if __name__ == "__main__":
    main()
