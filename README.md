# Preoperative Deep Cervical Muscle Size and Neck Pain Improvement After Anterior Cervical Surgery

Data and analysis code for a secondary analysis of the public Multi-Modal and Multi-View Cervical Spondylosis Dataset (MMCSD). The question is whether preoperative deep cervical muscle measures on MRI are associated with a clinically important improvement in neck pain one year after anterior cervical discectomy and fusion (ACDF) or anterior cervical corpectomy and fusion (ACCF).

Muscles were segmented automatically with [MuscleMap](https://github.com/MuscleMap/MuscleMap), an open-source deep-learning toolbox for quantitative muscle MRI (McKay et al., *J Imaging* 2024;10:262, doi:10.3390/jimaging10110262). Its cervical model (Weber et al., *Sci Rep* 2021;11:16567, doi:10.1038/s41598-021-95972-x) labels seven muscle groups on each side. The research questions use the multifidus/semispinalis cervicis (MFSS), longus colli/capitis, semispinalis capitis and splenius capitis labels; the exploratory analyses use all seven. Vertebral, disc and spinal cord volumes came from TotalSegmentator MRI 2.13.0 (exploratory analyses only).

Running `mmcsd_analysis.py` reproduces every statistic in the manuscript: Tables 1–3, the model checks, the outlier review, the sensitivity analyses, and the exploratory analyses.

## Reproduce the results
```
pip install -r requirements.txt
python mmcsd_analysis.py
```
The run takes about 1 minute, mostly for the bootstrap. It writes these files to `results/`:
- `results.txt`: the full log, in the same order as the Statistical Analysis section.
- `table1.csv`, `table2.csv`, `table3.csv`.

The reported results were produced with Python 3.13, pandas 3.0, NumPy 2.5, SciPy 1.18, and statsmodels 0.15.

## Repository contents
| Path | Contents |
|---|---|
| `mmcsd_analysis.py` | Complete statistical analysis |
| `data/high_pain_text.xlsx` | Original clinical file from the MMCSD repository ([github.com/sjyzy/CSMD](https://github.com/sjyzy/CSMD)); Sheet2 is the repository codebook |
| `data/SPONDY_MASTER_DATASET.csv` | One row per patient (n = 277): clinical variables and preoperative MRI measures (MuscleMap muscle volume, cross-sectional area (CSA) and intramuscular fat for 7 muscle groups, left and right; TotalSegmentator vertebral, disc and cord volumes; spinal canal measures with QC flags) |
| `results/` | Output of `mmcsd_analysis.py` |
| `upstream/` | Image-processing scripts and intermediate files that produced the imaging columns of the master dataset. See [`upstream/UPSTREAM.md`](upstream/UPSTREAM.md) |
| `ethics/PIDN_2026-003_IRB_Exemption.pdf` | Life West IRB determination of exemption (see Ethics below) |
| `qc/make_qc_overlays.py`, `qc/qc_rater.html` | Tools for visual quality control of the MuscleMap segmentations: one image per patient (plain slices above outlined slices) and a browser page for rating each one |
| `figures/make_figure2_segmentation.py` | Builds Figure 2 (MuscleMap outlines on axial T2). It needs the MMCSD images and MuscleMap masks, which are not stored here |

The analysis script re-derives age, VAS, syndrome, surgical approach and levels fused from the original repository file and checks them against the master dataset. Section 1 of the log reports 0 mismatches.

MRI images are not included. Download them from Synapse (below).

## Data source and license
The MMCSD was collected at the First Medical Center of the Chinese PLA General Hospital (January 2019 to December 2022). It is described in:

> Yu QS, et al. A multi-modal and multi-view cervical spondylosis imaging dataset. *Sci Data*. 2025;12:1080. doi:10.1038/s41597-025-05403-z

Dataset: Yu QS, et al. MMCSD: Multi-modal and Multi-view Cervical Spondylosis Imaging Dataset. Synapse; 2024. doi:10.7303/syn63903115

The MMCSD is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The files in `data/` and the derived imaging measures are redistributed under the same license. Changes from the original: imaging measures were added and the clinical variables were recoded, as described above. Code in this repository is under the MIT License (see `LICENSE`).

## Definitions (as coded)
- **Primary outcome:** a reduction of at least 3 points in neck pain VAS at one year. The code uses a 2.6-point threshold. VAS is recorded in whole numbers, so the two thresholds classify every patient the same way, and the script checks this.
- **Secondary outcome:** a reduction of at least 50% in VAS.
- **Covariates** (entered together in every model):
  - surgical approach: ACDF alone vs any corpectomy (repository code 3, combined ACDF and ACCF, is grouped with ACCF)
  - age
  - sex
  - number of levels fused
  - myelopathy
  - radiculopathy
- **Imaging measures:** standardized to the mean and SD of the imaging cohort (n = 250), so odds ratios are per 1 SD.
  - Research Question 1: mean of left and right multifidus/semispinalis cervicis (MFSS) intramuscular fat.
  - Research Question 2: flexor to extensor ratio, (left + right longus colli/capitis CSA) / (left + right MFSS CSA), using mean CSA across slices.
  - Research Question 3: MFSS CSA asymmetry, |L − R| / [(L + R)/2].
  - Research Question 4: extensor group CSA asymmetry, the same formula applied to summed MFSS, semispinalis capitis and splenius capitis CSA.
- **Significance:** Bonferroni α = 0.0125 for the 4 research questions and α = 0.0024 for the 21 exploratory asymmetry indices.

## Known limitations of the data and pipeline
1. **Sex and syndrome coding.** The data descriptor contradicts itself on sex: the text gives 134 female, but Table 5 gives 134 male. The repository codebook (1 = male) matches Table 5, and the script keeps the codebook coding. The descriptor's syndrome counts suggest the myelopathy and radiculopathy columns may be swapped in the spreadsheet. The script uses the codebook. Neither issue changes any odds ratio; only Table 1 descriptive rows would differ.
2. **Patients without imaging.** 27 of the 277 patients in the clinical file have no preoperative MRI in the repository. The descriptor does not explain why.
3. **Spinal canal measures.** MSCC equals 1.0 in all 250 scans, so it is not analyzed.
4. **Segmentation.** The MuscleMap cervical model was validated on Dixon MRI. The MMCSD scans are T2-weighted axial series of 8–12 slices.
5. **Reconstructed and missing scripts.**
   - The original mask-to-CSV script for the muscle measures was not saved. It was reconstructed (`upstream/muscle_metrics/`) and rerun on all 250 patients: size measures are identical, and intramuscular fat matches within k-means run-to-run variation. Study results are unchanged.
   - The extraction script for the TotalSegmentator vertebral, disc and cord volumes was not found. Those volumes are used only in exploratory analyses.
6. **Outliers.** IDs 79, 152, 163 and 237 were judged implausible after the segmentation output was reviewed. They are excluded only in a sensitivity analysis. Details are in section 5 of the log.

Scripts in `upstream/` are included exactly as they were run, so their hard-coded paths point to folders on the original workstation.

## Ethics
This analysis of de-identified public data was determined exempt by the Life Chiropractic College West Institutional Review Board on July 17, 2026, under 45 CFR 46.101(b), Exemption Category 4 (PIDN 2026-003.irb). The determination letter is in `ethics/`; it lists the study under its working title, "Predictions of Surgical Failure in Cervical Spondylotic Myelopathy." The original MMCSD data collection was approved by the Chinese PLA General Hospital ethics committee (IRB S2024-144-01).

## Contact
Sidharth Sreedar
