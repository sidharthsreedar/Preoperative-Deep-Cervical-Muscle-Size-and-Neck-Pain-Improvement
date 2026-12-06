"""
make_figure2_segmentation.py
============================
Builds Figure 2 for the Clinical Spine Surgery manuscript: axial T2 MRI with
MuscleMap outlines of the deep EXTENSORS (multifidus + semispinalis cervicis,
MFSS) and deep FLEXORS (longus colli/capitis), one panel per patient.

Outlines are drawn with line style (solid vs dashed), so the figure still reads
when the journal converts it to black and white.

STEP 1 - inspect one patient (finds which mask label is which muscle):
    python make_figure2_segmentation.py inspect ^
        --mri  "C:\\path\\to\\67_T2.nii.gz" ^
        --mask "C:\\path\\to\\67_musclemap.nii.gz" ^
        --csv  "C:\\path\\to\\MUSCLEMAP_VOL_CSA.csv" --id 67

STEP 2 - make the figure (two panels, A and B):
    python make_figure2_segmentation.py figure ^
        --csv "C:\\path\\to\\MUSCLEMAP_VOL_CSA.csv" ^
        --case 67 "C:\\...\\67_T2.nii.gz" "C:\\...\\67_musclemap.nii.gz" ^
        --case 42 "C:\\...\\42_T2.nii.gz" "C:\\...\\42_musclemap.nii.gz" ^
        --out Figure2_Segmentation

    Optional: --slice 67 14   (force axial slice 14 for patient 67)
              --gray         (black-and-white version; default is color)
              --labels EXT_L EXT_R FLEX_L FLEX_R  (skip auto-matching, give label numbers)

Requires: pip install nibabel numpy pandas matplotlib scipy
"""
import argparse, os, sys, re
import numpy as np
import nibabel as nib

FOV_MM = (110, 80)   # width x height of every panel, mm

MUSCLES = {
    "EXT_L": "Multifidus_Semispinalis_Cervicis_L",
    "EXT_R": "Multifidus_Semispinalis_Cervicis_R",
    "FLEX_L": "Longus_Colli_L",
    "FLEX_R": "Longus_Colli_R",
}


# ---------------------------------------------------------------- loading
def load_pair(mri_path, mask_path):
    mri = nib.as_closest_canonical(nib.load(mri_path))      # RAS: axis2 = axial
    msk = nib.as_closest_canonical(nib.load(mask_path))
    img = np.asarray(mri.dataobj, dtype=np.float32)
    lab = np.asarray(msk.dataobj).astype(np.int32)
    if img.ndim == 4:
        img = img[..., 0]
    if img.shape != lab.shape:
        sys.exit(f"ERROR: MRI shape {img.shape} != mask shape {lab.shape}. "
                 "Use the MRI that MuscleMap was run on.")
    zooms = np.abs(msk.header.get_zooms()[:3])
    return img, lab, zooms


def label_table(lab, zooms):
    vox_vol = float(np.prod(zooms))
    rows = []
    for v in np.unique(lab):
        if v == 0:
            continue
        idx = np.argwhere(lab == v)
        c = idx.mean(axis=0)
        rows.append(dict(label=int(v), voxels=len(idx), vol_mm3=len(idx) * vox_vol,
                         x=c[0], y=c[1], z=c[2]))
    return rows


def csv_row(csv_path, pid):
    import pandas as pd
    df = pd.read_csv(csv_path)
    r = df[df["ID"].astype(str) == str(pid)]
    if r.empty:
        sys.exit(f"ERROR: ID {pid} not found in {csv_path}")
    return r.iloc[0]


def auto_match(rows, row):
    """Match each mask label to the CSV muscle whose volume is closest."""
    vol_cols = [c for c in row.index if c.startswith("Vol_") and c.endswith("_mm3")]
    out = {}
    for r in rows:
        best, err = None, 1e9
        for c in vol_cols:
            ref = row[c]
            if ref is None or not np.isfinite(ref) or ref <= 0:
                continue
            e = abs(r["vol_mm3"] - ref) / ref
            if e < err:
                best, err = c[4:-4], e
        out[r["label"]] = (best, err)
    return out


def resolve_labels(lab, zooms, row, forced):
    """Group each label by closest CSV volume (side-agnostic), then assign
    L/R within a group by position (RAS canonical: larger x index = patient right)."""
    if forced:
        return dict(zip(["EXT_L", "EXT_R", "FLEX_L", "FLEX_R"], forced))
    rows = label_table(lab, zooms)
    match = auto_match(rows, row)
    found = {}
    for g, base in [("EXT", "Multifidus_Semispinalis_Cervicis"), ("FLEX", "Longus_Colli")]:
        cands = sorted([(err, r) for r in rows for (m, err) in [match[r["label"]]]
                        if m and m.rsplit("_", 1)[0] == base], key=lambda t: t[0])[:2]
        if len(cands) < 2:
            sys.exit(f"ERROR: could not auto-match {base}. Run 'inspect' and pass --labels.")
        for err, r in cands:
            if err > 0.05:
                print(f"  WARNING: {base} label {r['label']} is {err:.1%} off the CSV volume - check with 'inspect'.")
        left, right = sorted([r for _, r in cands], key=lambda r: r["x"])
        found[g + "_L"], found[g + "_R"] = left["label"], right["label"]
    return found


# ---------------------------------------------------------------- inspect
def cmd_inspect(a):
    img, lab, zooms = load_pair(a.mri, a.mask)
    print(f"\nMRI shape {img.shape}, voxel {zooms[0]:.2f} x {zooms[1]:.2f} x {zooms[2]:.2f} mm")
    rows = label_table(lab, zooms)
    match = auto_match(rows, csv_row(a.csv, a.id)) if a.csv else {}
    print(f"\n{'label':>6} {'voxels':>8} {'vol_mm3':>10}  {'side(x)':>8} {'AP(y)':>7}  best CSV match")
    for r in rows:
        m, e = match.get(r["label"], ("", 0))
        side = "R" if r["x"] > img.shape[0] / 2 else "L"
        tail = f"{m} ({e:.1%} off)" if m else ""
        print(f"{r['label']:>6} {r['voxels']:>8} {r['vol_mm3']:>10.0f}  {side:>8} {r['y']:>7.1f}  {tail}")
    print("\nIf the 4 deep-muscle matches are <5% off, auto-matching will work in 'figure' mode.")


# ---------------------------------------------------------------- figure
def pick_slice(lab, L):
    ext = np.isin(lab, [L["EXT_L"], L["EXT_R"]])
    flx = np.isin(lab, [L["FLEX_L"], L["FLEX_R"]])
    e = ext.sum(axis=(0, 1)); f = flx.sum(axis=(0, 1))
    score = np.minimum(e / max(e.max(), 1), f / max(f.max(), 1))   # both well represented
    return int(np.argmax(score))


def window(sl):
    lo, hi = np.percentile(sl[sl > 0] if (sl > 0).any() else sl, [1, 99.5])
    return np.clip((sl - lo) / max(hi - lo, 1e-6), 0, 1)


EXT_COL, FLEX_COL = "#14B8A6", "#FF6B4A"      # teal = deep extensors, coral = deep flexors


def smooth_mask(m, up=4, sigma=1.6):
    """Upsample + blur a binary mask so outlines are smooth instead of pixel-stepped."""
    from scipy.ndimage import zoom, gaussian_filter
    return gaussian_filter(zoom(m.astype(float), up, order=1), sigma)


def draw_panel(ax, img, lab, zooms, L, z, letter, outcome, ratio, color):
    import matplotlib.patheffects as pe
    sl = img[:, :, z]; ls = lab[:, :, z]
    # identical physical field of view in every panel so muscle sizes are comparable
    deep = np.isin(ls, [L["EXT_L"], L["EXT_R"], L["FLEX_L"], L["FLEX_R"]])
    pts = np.argwhere(deep)
    cx, cy = (pts.min(axis=0) + pts.max(axis=0)) / 2
    hw, hh = FOV_MM[0] / 2 / zooms[0], FOV_MM[1] / 2 / zooms[1]
    x0, x1 = int(max(cx - hw, 0)), int(min(cx + hw, sl.shape[0]))
    y0, y1 = int(max(cy - hh, 0)), int(min(cy + hh, sl.shape[1]))
    crop = window(sl[x0:x1, y0:y1]).T ** 0.9              # rows = AP, cols = L-R
    lcrop = ls[x0:x1, y0:y1].T
    extent = [0, crop.shape[1] * zooms[0], 0, crop.shape[0] * zooms[1]]
    crop = crop[:, ::-1]; lcrop = lcrop[:, ::-1]           # radiological: patient right on viewer left
    ax.imshow(crop, cmap="gray", origin="lower", extent=extent, interpolation="bicubic")
    halo = [pe.withStroke(linewidth=2.6, foreground=(0, 0, 0, 0.55))]
    groups = [("EXT", EXT_COL, "solid", "MFSS", -1), ("FLEX", FLEX_COL, (0, (3.2, 1.6)), "LC", +1)]
    for g, col, style, tag, side in groups:
        m = np.isin(lcrop, [L[g + "_L"], L[g + "_R"]])
        sm = smooth_mask(m)
        Xg = np.linspace(0, extent[1], sm.shape[1]); Yg = np.linspace(0, extent[3], sm.shape[0])
        if color:
            ax.contourf(Xg, Yg, sm, levels=[0.5, 10], colors=[col], alpha=0.38, antialiased=True)
            cs = ax.contour(Xg, Yg, sm, levels=[0.5], colors=[col], linewidths=1.7)
        else:
            cs = ax.contour(Xg, Yg, sm, levels=[0.5], colors="white", linewidths=1.6, linestyles=[style])
        for c in getattr(cs, "collections", [cs]):
            c.set_path_effects(halo + [pe.Normal()])
        # small tag next to the muscle pair
        yy, xx = np.nonzero(m)
        if len(xx):
            tx = (xx.min() + xx.max()) / 2 * zooms[0]
            ty = (yy.min() if side < 0 else yy.max()) * zooms[1] + side * 3.2
            ax.text(tx, ty, tag, ha="center", va="top" if side < 0 else "bottom", fontsize=7.5,
                    fontweight="bold", color="white",
                    bbox=dict(boxstyle="round,pad=0.25,rounding_size=0.6",
                              fc=col if color else (0, 0, 0, 0.6), ec="none", alpha=0.95))
    # scale bar
    sx, sy = extent[1] * 0.05, extent[3] * 0.06
    shadow = [pe.withStroke(linewidth=2.2, foreground=(0, 0, 0, 0.45))]
    ax.plot([sx, sx + 10], [sy, sy], color="white", lw=2.2, solid_capstyle="butt", path_effects=shadow)
    ax.text(sx + 5, sy + 1.6, "10 mm", color="white", ha="center", va="bottom", fontsize=7.5,
            path_effects=shadow)
    for xpos, t in [(0.025, "R"), (0.975, "L")]:
        ax.text(xpos, 0.5, t, transform=ax.transAxes, color="white", fontsize=8, ha="center",
                va="center", alpha=0.9, path_effects=shadow)
    # header: letter + outcome on the left, ratio pill on the right
    ax.text(0.0, 1.035, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", color="#111")
    ax.text(0.07, 1.04, outcome, transform=ax.transAxes, fontsize=9.5, va="bottom", color="#333")
    ax.text(1.0, 1.04, f"Flexor:extensor ratio {ratio:.2f}", transform=ax.transAxes, fontsize=8, ha="right",
            va="bottom", color="#333",
            bbox=dict(boxstyle="round,pad=0.3,rounding_size=0.8", fc="#F1F3F5", ec="none"))
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def cmd_figure(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt, logging
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    plt.rcParams["font.family"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    plt.rcParams["pdf.fonttype"] = 42
    color = not a.gray
    force_slice = {str(k): int(v) for k, v in (a.slice or [])}
    n = len(a.case)
    fig, axes = plt.subplots(1, n, figsize=(3.7 * n, 3.45))
    axes = np.atleast_1d(axes)
    log = []
    for i, (pid, mri, mask) in enumerate(a.case):
        print(f"\nPatient {pid}")
        img, lab, zooms = load_pair(mri, mask)
        row = csv_row(a.csv, pid)
        L = resolve_labels(lab, zooms, row, a.labels)
        print("  labels:", L)
        z = force_slice.get(str(pid), pick_slice(lab, L))
        ratio = ((row["CSA_Longus_Colli_L_mm2"] + row["CSA_Longus_Colli_R_mm2"]) /
                 (row["CSA_Multifidus_Semispinalis_Cervicis_L_mm2"] + row["CSA_Multifidus_Semispinalis_Cervicis_R_mm2"]))
        outcome = a.captions[i] if a.captions and i < len(a.captions) else f"Patient {pid}"
        draw_panel(axes[i], img, lab, zooms, L, z, "ABCDEF"[i], outcome, ratio, color)
        log.append(f"Panel {'ABCDEF'[i]}: ID {pid}, axial slice {z}, ratio {ratio:.3f}")
        print("  " + log[-1])
    if color:
        handles = [Patch(fc=EXT_COL + "66", ec=EXT_COL, lw=1.6, label="Deep extensors: multifidus + semispinalis cervicis (MFSS)"),
                   Patch(fc=FLEX_COL + "66", ec=FLEX_COL, lw=1.6, label="Deep flexors: longus colli and capitis (LC)")]
    else:
        handles = [Line2D([0], [0], color="black", lw=1.6, label="Deep extensors (MFSS)"),
                   Line2D([0], [0], color="black", lw=1.6, ls=(0, (3, 1.6)), label="Deep flexors (LC)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5,
               handlelength=1.6, columnspacing=2.2)
    plt.tight_layout(rect=[0, 0.07, 1, 0.97], w_pad=1.2)
    out = a.out
    fig.savefig(out + ".tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(out + ".pdf", dpi=600)
    fig.savefig(out + "_preview.png", dpi=150)
    with open(out + "_slices.txt", "w") as fh:
        fh.write("\n".join(log) + "\n")
    print(f"\nSaved {out}.tif (600 dpi), {out}.pdf, {out}_preview.png, {out}_slices.txt")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    pi = sub.add_parser("inspect")
    pi.add_argument("--mri", required=True); pi.add_argument("--mask", required=True)
    pi.add_argument("--csv"); pi.add_argument("--id")
    pf = sub.add_parser("figure")
    pf.add_argument("--csv", required=True)
    pf.add_argument("--case", nargs=3, action="append", required=True, metavar=("ID", "MRI", "MASK"))
    pf.add_argument("--slice", nargs=2, action="append", metavar=("ID", "Z"))
    pf.add_argument("--labels", nargs=4, type=int, metavar=("EXT_L", "EXT_R", "FLEX_L", "FLEX_R"))
    pf.add_argument("--captions", nargs="+")
    pf.add_argument("--gray", action="store_true", help="black-and-white version (solid vs dashed outlines)")
    pf.add_argument("--out", default="Figure2_Segmentation")
    a = p.parse_args()
    cmd_inspect(a) if a.cmd == "inspect" else cmd_figure(a)


if __name__ == "__main__":
    main()
