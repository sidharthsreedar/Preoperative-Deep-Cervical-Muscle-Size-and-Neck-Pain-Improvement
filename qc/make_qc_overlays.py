"""
make_qc_overlays.py
===================
Builds one image (JPEG) per patient for visual quality control (QC) of the MuscleMap
segmentations. Each image shows every axial slice of the T2 image twice: the
plain image on top and the same slice with the muscle outlines underneath, so
a rater can judge each boundary against the anatomy.

Outlines:
  orange = multifidus + semispinalis cervicis (MFSS), labels 1111 (L) / 1112 (R)
  cyan   = longus colli/capitis (LC),                  labels 1151 (L) / 1152 (R)
  thin green = all other MuscleMap muscles (for context only)

Images are shown in radiological convention: patient's right on the left of
the screen, anterior at the top. Every panel is marked R / L.

Inputs per patient ID (same layout as rebuild_musclemap_metrics.py):
  <musclemap_dir>/<ID>/<ID>_dseg.nii.gz
  <image_dir>/<ID>.nii.gz

Usage (Windows example):
  pip install nibabel numpy matplotlib pandas
  python make_qc_overlays.py --musclemap_dir "C:\\...\\musclemap_results" ^
                             --image_dir "C:\\...\\TRASAG" --out qc_overlays
  Optional: --ids 6 14 19   (only these patients)

Output: qc_overlays/<ID>_qc.jpg for each patient, plus qc_overlays/_log.csv
listing any patient whose files were missing or failed.
"""
import argparse, os, math, glob
import numpy as np, nibabel as nib, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MFSS = (1111, 1112)
LC = (1151, 1152)
OTHER = (1101, 1102, 1121, 1122, 1131, 1132, 1141, 1142, 1161, 1162)


def load(pid, mm_dir, img_dir):
    seg = nib.as_closest_canonical(nib.load(os.path.join(mm_dir, str(pid), f"{pid}_dseg.nii.gz")))
    img = nib.as_closest_canonical(nib.load(os.path.join(img_dir, f"{pid}.nii.gz")))
    d = np.asarray(seg.dataobj).astype(np.int32)
    im = img.get_fdata()
    if im.shape != d.shape:
        raise ValueError(f"image {im.shape} and mask {d.shape} differ")
    return im, d


def view(a):
    # canonical RAS array: axis0 = x (to patient right), axis1 = y (to anterior)
    # transpose -> rows = y, cols = x; origin lower puts anterior at the top;
    # flip columns so patient right is on the screen left (radiological)
    return a.T[:, ::-1]


def crop_box(d, pad=12):
    m = np.isin(d, MFSS + LC + OTHER).any(axis=2)
    if not m.any():
        return slice(None), slice(None)
    xs, ys = np.where(m)
    return (slice(max(xs.min() - pad, 0), xs.max() + pad + 1),
            slice(max(ys.min() - pad, 0), ys.max() + pad + 1))


def make_png(pid, im, d, out_path):
    zs = [z for z in range(d.shape[2]) if np.isin(d[:, :, z], MFSS + LC).any()]
    if not zs:
        zs = list(range(d.shape[2]))
    sx, sy = crop_box(d)
    n = len(zs)
    cols = min(n, 6)
    blocks = math.ceil(n / cols)
    fig, axes = plt.subplots(2 * blocks, cols, figsize=(2.6 * cols, 2.9 * 2 * blocks), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for i, z in enumerate(zs):
        b, c = divmod(i, cols)
        sl = im[sx, sy, z]
        lo, hi = np.percentile(sl, [1, 99.5])
        lab = d[sx, sy, z]
        for row, outlines in ((2 * b, False), (2 * b + 1, True)):
            ax = axes[row, c]
            ax.imshow(view(sl), cmap="gray", vmin=lo, vmax=hi, origin="lower", interpolation="nearest")
            if outlines:
                for labs, col, lw in ((OTHER, "#c6ff3d", 0.6), (MFSS, "#ff8c00", 1.1), (LC, "#00e5ff", 1.1)):
                    for L in labs:
                        k = lab == L
                        if k.any():
                            ax.contour(view(k.astype(float)), levels=[0.5], colors=col, linewidths=lw, origin="lower")
            ax.text(0.02, 0.97, "R", color="yellow", fontsize=8, va="top", transform=ax.transAxes)
            ax.text(0.98, 0.97, "L", color="yellow", fontsize=8, va="top", ha="right", transform=ax.transAxes)
            ax.set_title(f"slice {z + 1}/{d.shape[2]}" + ("" if outlines else " (plain)"), fontsize=8)
    fig.suptitle(f"ID {pid}   orange = MFSS   cyan = longus colli/capitis   green = other muscles", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out_path, dpi=110, pil_kwargs={"quality": 88})
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--musclemap_dir", required=True)
    p.add_argument("--image_dir", required=True)
    p.add_argument("--out", default="qc_overlays")
    p.add_argument("--ids", nargs="*", type=int)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ids = a.ids or sorted(int(os.path.basename(x)) for x in glob.glob(os.path.join(a.musclemap_dir, "*"))
                          if os.path.basename(x).isdigit())
    log = []
    for pid in ids:
        try:
            im, d = load(pid, a.musclemap_dir, a.image_dir)
            make_png(pid, im, d, os.path.join(a.out, f"{pid}_qc.jpg"))
            log.append((pid, "ok", ""))
            print(f"{pid}: ok")
        except Exception as e:
            log.append((pid, "failed", str(e)))
            print(f"{pid}: FAILED - {e}")
    pd.DataFrame(log, columns=["ID", "status", "error"]).to_csv(os.path.join(a.out, "_log.csv"), index=False)
    print(f"\nDone: {sum(s == 'ok' for _, s, _ in log)} of {len(log)} patients.")


if __name__ == "__main__":
    main()
