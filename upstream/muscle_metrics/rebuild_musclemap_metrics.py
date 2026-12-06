"""
Rebuild MUSCLEMAP_VOL_CSA.csv and MUSCLEMAP_IMF.csv from the MuscleMap segmentations.

The original conversion script was not saved. This script reconstructs it. Run on all 250 patients:
  - volume, CSA, max CSA, slice counts and asymmetry match the original CSVs to 7 significant digits;
  - IMF matches within k-means run-to-run variation (median difference 0.001; 95th percentile 0.007).
See RESULTS.md in this folder.

Inputs per patient ID:
  <musclemap_dir>/<ID>/<ID>_dseg.nii.gz   MuscleMap cervical segmentation
  <image_dir>/<ID>.nii.gz                  axial T2-weighted MRI that was segmented

Labels (MuscleMap cervical model): left = xxx1, right = xxx2
  1101/1102 levator scapulae, 1111/1112 multifidus + semispinalis cervicis (MFSS),
  1121/1122 semispinalis capitis, 1131/1132 splenius capitis, 1141/1142 sternocleidomastoid,
  1151/1152 longus colli (includes longus capitis), 1161/1162 trapezius.
  Other labels (4101, 4102, 5111) are not muscles of interest and are ignored.

Size measures (whole muscle):
  Vol      = voxel count x voxel volume (mm3)
  CSA      = mean in-plane area over the axial slices that contain the muscle (mm2)
  CSA_max  = largest single-slice area (mm2)
  n_slices = number of axial slices containing the muscle
  AI       = |L - R| / ((L + R) / 2) x 100

Intramuscular fat (IMF), T2-weighted intensity method:
  Within each muscle mask, voxels with intensity 0 or above the muscle's 99th percentile are dropped.
  The remaining intensities are split into 2 clusters with k-means (same settings as MuscleMap
  mm_extract_metrics: k-means++, n_init=20, tol=0.001, max_iter=1000). IMF = proportion of voxels in
  the higher-intensity cluster. IMF is a relative measure on T2 images, not a Dixon fat fraction.
  IMF_Mean_Extensors = mean of MFSS, semispinalis capitis and splenius capitis (L and R);
  IMF_Mean_Flexors = mean of SCM and longus colli (L and R); IMF_Mean_All = mean of all 14.

Usage:
  python rebuild_musclemap_metrics.py --musclemap_dir musclemap_results --image_dir TRASAG \
      --out_vol MUSCLEMAP_VOL_CSA_rebuilt.csv --out_imf MUSCLEMAP_IMF_rebuilt.csv [--ids 1 2 3]
"""
import argparse, os
import numpy as np, pandas as pd, nibabel as nib
from sklearn.cluster import KMeans

MUSCLES = ["Levator_Scapulae", "Multifidus_Semispinalis_Cervicis", "Semispinalis_Capitis",
           "Splenius_Capitis", "SCM", "Longus_Colli", "Trapezius"]
LABEL = {(m, s): 1100 + 10 * i + (1 if s == "L" else 2) for i, m in enumerate(MUSCLES) for s in "LR"}
EXTENSORS = ["Multifidus_Semispinalis_Cervicis", "Semispinalis_Capitis", "Splenius_Capitis"]
FLEXORS = ["SCM", "Longus_Colli"]
ai = lambda l, r: abs(l - r) / ((l + r) / 2) * 100


def imf_kmeans(values, seed=0):
    v = values[values > 0]
    v = v[v <= np.percentile(values, 99)]
    km = KMeans(n_clusters=2, init="k-means++", tol=0.001, n_init=20, max_iter=1000, random_state=seed)
    lab = km.fit_predict(v.reshape(-1, 1))
    return float(np.mean(lab == np.argmax(km.cluster_centers_.ravel())))


def process(pid, mm_dir, img_dir, seed=0):
    seg = nib.load(os.path.join(mm_dir, str(pid), f"{pid}_dseg.nii.gz"))
    d = np.asarray(seg.dataobj)
    zx, zy, zz = (float(z) for z in seg.header.get_zooms()[:3])
    vox_vol, pix_area = zx * zy * zz, zx * zy
    img = nib.load(os.path.join(img_dir, f"{pid}.nii.gz")).get_fdata()
    assert img.shape == d.shape, f"{pid}: image/mask shape mismatch"
    vol, imf = {"ID": pid}, {"ID": pid}
    for m in MUSCLES:
        for s in "LR":
            k = d == LABEL[(m, s)]
            per = k.sum(axis=(0, 1)); per = per[per > 0]
            vol[f"Vol_{m}_{s}_mm3"] = k.sum() * vox_vol
            vol[f"CSA_{m}_{s}_mm2"] = per.mean() * pix_area if len(per) else np.nan
            vol[f"CSA_max_{m}_{s}_mm2"] = per.max() * pix_area if len(per) else np.nan
            vol[f"n_slices_{m}_{s}"] = float(len(per))
            imf[f"IMF_{m}_{s}"] = imf_kmeans(img[k], seed) if k.any() else np.nan
    for m in MUSCLES:
        vol[f"AI_Vol_{m}"] = ai(vol[f"Vol_{m}_L_mm3"], vol[f"Vol_{m}_R_mm3"])
        vol[f"AI_CSA_{m}"] = ai(vol[f"CSA_{m}_L_mm2"], vol[f"CSA_{m}_R_mm2"])
    vol["Total_Muscle_Vol_mm3"] = sum(vol[f"Vol_{m}_{s}_mm3"] for m in MUSCLES for s in "LR")
    vol["Mean_Muscle_CSA_mm2"] = np.mean([vol[f"CSA_{m}_{s}_mm2"] for m in MUSCLES for s in "LR"])
    mean_of = lambda ms: np.mean([imf[f"IMF_{m}_{s}"] for m in ms for s in "LR"])
    imf["IMF_Mean_All"], imf["IMF_Mean_Extensors"], imf["IMF_Mean_Flexors"] = mean_of(MUSCLES), mean_of(EXTENSORS), mean_of(FLEXORS)
    for m in MUSCLES:
        imf[f"IMF_AI_{m}"] = ai(imf[f"IMF_{m}_L"], imf[f"IMF_{m}_R"])
    return vol, imf


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--musclemap_dir", required=True)
    ap.add_argument("--image_dir", required=True)
    ap.add_argument("--out_vol", default="MUSCLEMAP_VOL_CSA_rebuilt.csv")
    ap.add_argument("--out_imf", default="MUSCLEMAP_IMF_rebuilt.csv")
    ap.add_argument("--ids", nargs="*", type=int)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    ids = a.ids or sorted(int(x) for x in os.listdir(a.musclemap_dir) if x.isdigit())
    V, I = [], []
    for n, pid in enumerate(ids, 1):
        v, i = process(pid, a.musclemap_dir, a.image_dir, a.seed); V.append(v); I.append(i)
        print(f"[{n}/{len(ids)}] {pid}", flush=True)
    pd.DataFrame(V).to_csv(a.out_vol, index=False); pd.DataFrame(I).to_csv(a.out_imf, index=False)
