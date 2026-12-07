"""
Build two 250-page PDFs of preoperative axial T2 slices (MMCSD), one page per patient:
  1. T2_axial_plain.pdf            - plain slices
  2. T2_axial_MFSS_LC_outlines.pdf - same slices with MuscleMap outlines
     MFSS (multifidus + semispinalis cervicis, labels 1111/1112) = deep extensors, teal, solid
     Longus colli (labels 1151/1152)                             = deep flexors, coral, dashed
Every slice that contains either muscle is shown, same crop on both PDFs.
Images in radiological convention (patient right on viewer left), anterior up.

Inputs:
  --trasag DIR   folder holding the axial T2 images, <ID>.nii.gz (download from Synapse, see README)
  --masks  DIR   MuscleMap masks, <ID>/<ID>_dseg.nii.gz (segmentations/musclemap in this repo)

Usage (from the repository root):
  pip install nibabel numpy scipy matplotlib img2pdf
  python qc/make_muscle_qc_pdfs.py render   --trasag PATH/TO/T2 --masks segmentations/musclemap --scratch qc_pages
  python qc/make_muscle_qc_pdfs.py assemble --scratch qc_pages --out qc
  Optional for render: --ids 42 67 (only these patients), or --start i --stop j (a batch by position)

Pages are rendered at 120 dpi and stored as JPEG (quality 78), which keeps each PDF under 50 MB.
"""
import argparse, os, glob, io
import numpy as np, nibabel as nib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage

EXT, FLEX = (1111, 1112), (1151, 1152)
EXT_COL, FLEX_COL = "#14B8A6", "#FF6B4A"
FOV = 100.0          # mm, square field of view per tile
DPI = 120

def smooth(mask, up=4, sigma=1.5):
    m = ndimage.zoom(mask.astype(float), up, order=1)
    return ndimage.gaussian_filter(m, sigma)

def load(pid, trasag, masks):
    t = nib.as_closest_canonical(nib.load(os.path.join(trasag, f"{pid}.nii.gz")))
    m = nib.as_closest_canonical(nib.load(os.path.join(masks, str(pid), f"{pid}_dseg.nii.gz")))
    assert t.shape == m.shape and np.allclose(t.affine, m.affine, atol=1e-3), f"{pid}: T2/mask mismatch"
    return np.asarray(t.dataobj, dtype=float), np.asarray(m.dataobj), t.header.get_zooms()[:2]

def page(pid, img, seg, zooms, overlay):
    dx, dy = zooms
    ext, flex = np.isin(seg, EXT), np.isin(seg, FLEX)
    both = ext | flex
    zs = [z for z in range(seg.shape[2]) if both[:, :, z].any()]
    xs, ys, _ = np.where(both)
    cx, cy = (xs.min() + xs.max()) / 2 * dx, (ys.min() + ys.max()) / 2 * dy
    x0, x1 = int(max(0, (cx - FOV/2) / dx)), int(min(seg.shape[0], np.ceil((cx + FOV/2) / dx)))
    y0, y1 = int(max(0, (cy - FOV/2) / dy)), int(min(seg.shape[1], np.ceil((cy + FOV/2) / dy)))
    crop = img[x0:x1, y0:y1, :]
    lo, hi = np.percentile(crop[:, :, zs], [0.5, 99.5])

    fig, axes = plt.subplots(2, 5, figsize=(11, 8.5), dpi=DPI, facecolor="black")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.80, bottom=0.13, wspace=0.04, hspace=0.06)
    title = f"Patient {pid}  ·  preoperative axial T2"
    fig.text(0.02, 0.95, title, color="white", fontsize=16, weight="bold", va="center")
    if overlay:
        fig.text(0.02, 0.905, "MuscleMap:", color="white", fontsize=11, va="center")
        fig.text(0.115, 0.905, "━━ MFSS (deep extensors)", color=EXT_COL, fontsize=11, va="center", weight="bold")
        fig.text(0.36, 0.905, "╍╍ longus colli (deep flexors)", color=FLEX_COL, fontsize=11, va="center", weight="bold")
    else:
        fig.text(0.02, 0.905, "No overlay. Same slices and crop as the outlined version.", color="#BBBBBB", fontsize=11, va="center")
    fig.text(0.02, 0.035, f"Radiological convention: patient right on viewer left, anterior up.  {int(FOV)} × {int(FOV)} mm field.  "
             f"Scale bar 10 mm.  Slice numbers are file slice index (1 = most inferior) of {seg.shape[2]}.",
             color="#BBBBBB", fontsize=8.5)
    ext_x = [x0*dx, x1*dx]; ext_y = [y0*dy, y1*dy]
    for k, ax in enumerate(axes.flat):
        ax.set_facecolor("black"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        if k >= len(zs): ax.axis("off"); continue
        z = zs[k]
        ax.imshow(crop[:, :, z].T, cmap="gray", vmin=lo, vmax=hi, origin="lower",
                  extent=[ext_x[0], ext_x[1], ext_y[0], ext_y[1]], interpolation="bicubic")
        if overlay:
            for mask, col, ls in ((ext, EXT_COL, "-"), (flex, FLEX_COL, "--")):
                m2 = mask[x0:x1, y0:y1, z]
                if not m2.any(): continue
                sm = smooth(m2)
                gx = np.linspace(ext_x[0] + dx/2, ext_x[1] - dx/2, sm.shape[0])
                gy = np.linspace(ext_y[0] + dy/2, ext_y[1] - dy/2, sm.shape[1])
                ax.contour(gx, gy, sm.T, levels=[0.5], colors=[col], linewidths=1.3, linestyles=ls)
        ax.set_xlim(cx + FOV/2, cx - FOV/2)        # radiological: patient right (+x) on the left
        ax.set_ylim(cy - FOV/2, cy + FOV/2)
        ax.set_aspect("equal")
        ax.set_title(f"Slice {z+1}", color="white", fontsize=10, pad=3)
        if k == 0:
            ax.text(0.04, 0.95, "R", transform=ax.transAxes, color="white", fontsize=10, weight="bold", va="top")
            ax.text(0.5, 0.95, "A", transform=ax.transAxes, color="white", fontsize=10, weight="bold", va="top", ha="center")
            xb = cx - FOV/2 + 6; yb = cy - FOV/2 + 6           # bottom-right corner on screen
            ax.plot([xb + 10, xb], [yb, yb], color="white", lw=2.5, solid_capstyle="butt")
    buf = io.BytesIO(); fig.savefig(buf, format="jpg", dpi=DPI, facecolor="black", pil_kwargs={"quality": 78}); plt.close(fig)
    return buf.getvalue()

def cover(overlay, n):
    fig = plt.figure(figsize=(11, 8.5), dpi=DPI, facecolor="white")
    t = ("Preoperative axial T2 with MuscleMap outlines" if overlay else "Preoperative axial T2 (no overlay)")
    lines = [
        t, "",
        "Preoperative Deep Cervical Muscle Size and Neck Pain Improvement",
        f"MMCSD dataset (Yin et al., Sci Data 2025), {n} patients, one page per patient, ordered by patient ID.", "",
        "Each page shows every axial slice that contains MFSS or longus colli in the MuscleMap segmentation,",
        "using the same slices and crop in both PDFs so pages can be compared side by side.",
    ]
    if overlay:
        lines += ["", "Teal solid outline: MFSS, multifidus + semispinalis cervicis (deep extensors), MuscleMap labels 1111/1112.",
                  "Coral dashed outline: longus colli (deep flexors), MuscleMap labels 1151/1152.",
                  "Outlines are the automated segmentations used for the CSA measurements, lightly smoothed for display."]
    lines += ["", "Radiological convention (patient right on viewer left), anterior up, 100 × 100 mm field per slice.",
              "Generated by make_muscle_qc_pdfs.py."]
    for i, L in enumerate(lines):
        fig.text(0.08, 0.85 - i*0.04, L, fontsize=18 if i == 0 else 11.5, weight="bold" if i == 0 else "normal")
    buf = io.BytesIO(); fig.savefig(buf, format="jpg", dpi=DPI, pil_kwargs={"quality": 90}); plt.close(fig)
    return buf.getvalue()

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["render", "assemble"])
    ap.add_argument("--trasag"); ap.add_argument("--masks"); ap.add_argument("--scratch", required=True)
    ap.add_argument("--out"); ap.add_argument("--ids", nargs="*", type=int)
    ap.add_argument("--start", type=int, default=0); ap.add_argument("--stop", type=int, default=10**6)
    a = ap.parse_args()
    for v in ("plain", "outlined"): os.makedirs(os.path.join(a.scratch, v), exist_ok=True)
    if a.cmd == "render":
        ids = a.ids or sorted(int(d) for d in os.listdir(a.masks) if d.isdigit())[a.start:a.stop]
        for pid in ids:
            img, seg, zooms = load(pid, a.trasag, a.masks)
            for v, ov in (("plain", False), ("outlined", True)):
                open(os.path.join(a.scratch, v, f"{pid:04d}.jpg"), "wb").write(page(pid, img, seg, zooms, ov))
            print(pid, end=" ", flush=True)
    else:
        import img2pdf
        letter = (img2pdf.in_to_pt(11), img2pdf.in_to_pt(8.5))
        lay = img2pdf.get_layout_fun(letter)
        for v, ov, name in (("plain", False, "T2_axial_plain.pdf"), ("outlined", True, "T2_axial_MFSS_LC_outlines.pdf")):
            pages = sorted(glob.glob(os.path.join(a.scratch, v, "*.jpg")))
            cov = os.path.join(a.scratch, f"cover_{v}.jpg"); open(cov, "wb").write(cover(ov, len(pages)))
            with open(os.path.join(a.out, name), "wb") as f: f.write(img2pdf.convert([cov] + pages, layout_fun=lay))
            print(name, len(pages), "pages", round(os.path.getsize(os.path.join(a.out, name))/1e6, 1), "MB")

if __name__ == "__main__":
    main()
