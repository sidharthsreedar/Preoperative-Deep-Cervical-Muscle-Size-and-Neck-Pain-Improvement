# MuscleMap segmentations

`musclemap/<ID>/<ID>_dseg.nii.gz`: the automated muscle segmentation for each of the 250 patients with a preoperative axial T2 MRI. The folder layout is MuscleMap's own output layout, so the scripts in `qc/`, `figures/` and `upstream/muscle_metrics/` read it directly.

- **Made with:** [MuscleMap](https://github.com/MuscleMap/MuscleMap), cervical model, run on the MMCSD axial T2 images.
- **Geometry:** each mask has the same grid and affine as its T2 image (`<ID>.nii.gz` on Synapse; see [Getting the MRI images](../README.md#getting-the-mri-images)).
- **Checked:** all 250 masks reproduce the MFSS and longus colli volumes in [`upstream/intermediate_files/MUSCLEMAP_VOL_CSA.csv`](../upstream/intermediate_files/MUSCLEMAP_VOL_CSA.csv) exactly.
- **Look at them:** [`qc/T2_axial_MFSS_LC_outlines.pdf`](../qc/T2_axial_MFSS_LC_outlines.pdf) shows them on the T2 images, one page per patient.

## Labels
Left ends in 1, right ends in 2.

| Label (L / R) | Muscle | Used in |
|---|---|---|
| 1101 / 1102 | Levator scapulae | Exploratory |
| **1111 / 1112** | **Multifidus + semispinalis cervicis (MFSS), deep extensors** | Research Questions 1–4 |
| 1121 / 1122 | Semispinalis capitis | Research Question 4, exploratory |
| 1131 / 1132 | Splenius capitis | Research Question 4, exploratory |
| 1141 / 1142 | Sternocleidomastoid | Exploratory |
| **1151 / 1152** | **Longus colli (includes longus capitis), deep flexors** | Research Question 2 |
| 1161 / 1162 | Trapezius | Exploratory |
| 4101, 4102, 5111, 5112 | Not muscles of interest | Ignored |

Label map from [`upstream/muscle_metrics/rebuild_musclemap_metrics.py`](../upstream/muscle_metrics/rebuild_musclemap_metrics.py).

License: CC BY 4.0, the same as the MMCSD images they were made from.
