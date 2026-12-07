# Data

| File | What it is |
|---|---|
| [`SPONDY_MASTER_DATASET.csv`](SPONDY_MASTER_DATASET.csv) | **The analysis dataset.** One row per patient (n = 277). Clinical variables recoded from the MMCSD file, outcome flags, and every preoperative MRI measure: MuscleMap volume, CSA and intramuscular fat for 7 muscle groups (left and right), TotalSegmentator vertebral, disc and cord volumes, and spinal canal measures with QC flags. `has_imaging` = 1 for the 250 patients with an axial T2 MRI |
| [`high_pain_text.xlsx`](high_pain_text.xlsx) | The original clinical file from the MMCSD repository ([github.com/sjyzy/CSMD](https://github.com/sjyzy/CSMD)). Sheet2 is the repository codebook. `mmcsd_analysis.py` re-derives the clinical columns from this file and checks them against the master dataset |
| [`axial_T2_synapse_files.csv`](axial_T2_synapse_files.csv) | The 250 axial T2 images used in this study, with their Synapse IDs, sizes and MD5 checksums. Use it to download the right files (see [Getting the MRI images](../README.md#getting-the-mri-images)) |
| [`synapse_manifest.csv`](synapse_manifest.csv) | Synapse's manifest of all 429 MMCSD image files, axial and sagittal |

Where each imaging column comes from is documented in [`../upstream/UPSTREAM.md`](../upstream/UPSTREAM.md).

**Coding notes**
- Sex follows the repository codebook (1 = male, 2 = female). `sex_cohort_label` is an earlier label that is reversed; it is kept only to document the discrepancy and is not used.
- `Outcome` (Responder/Non-Responder) is an older outcome definition and is not the MCID used in the analysis. The analysis builds its outcome from `vas_pre` and `vas_post`.

License: CC BY 4.0, the same as the MMCSD.
