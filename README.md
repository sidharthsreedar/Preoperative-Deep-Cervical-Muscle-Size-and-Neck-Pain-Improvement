# Preoperative Deep Cervical Muscle Size and Neck Pain Improvement After Anterior Cervical Surgery

[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.13](https://img.shields.io/badge/python-3.13-3776AB.svg)](requirements.txt)
[![IRB: exempt](https://img.shields.io/badge/IRB-exempt%20(Life%20West%202026--003)-success.svg)](ethics/PIDN_2026-003_IRB_Exemption.pdf)
![Status: manuscript in preparation](https://img.shields.io/badge/status-manuscript%20in%20preparation-orange.svg)

**Do the deep neck muscles on a preoperative MRI tell us who will get meaningful neck pain relief one year after anterior cervical surgery?**

This repository has the data, code, segmentations and output for a secondary analysis of the public **Multi-Modal and Multi-View Cervical Spondylosis Dataset (MMCSD)**: 277 patients who had anterior cervical discectomy and fusion (ACDF) or anterior cervical corpectomy and fusion (ACCF), 250 of them with a preoperative axial T2 MRI. One command reproduces every number in the manuscript.

<p align="center">
  <img src="figures/Figure2_Segmentation.png" alt="Axial T2 MRI of two patients with MuscleMap outlines of the deep extensors (teal) and deep flexors (coral)" width="900">
</p>
<p align="center"><sub><b>Figure 2.</b> Automated MuscleMap segmentation on preoperative axial T2. (A) Patient 67, flexor:extensor ratio 0.15, met the MCID. (B) Patient 42, ratio 0.21, did not. Teal: deep extensors (multifidus + semispinalis cervicis, MFSS). Coral: deep flexors (longus colli and capitis).</sub></p>

---

## Contents
- [Key results](#key-results)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [How the study works](#how-the-study-works)
- [Segmentation quality control](#segmentation-quality-control)
- [Getting the MRI images](#getting-the-mri-images)
- [Known limitations](#known-limitations-of-the-data-and-pipeline)
- [Data source and license](#data-source-and-license)
- [Ethics](#ethics)
- [Contact](#contact)

## Key results
Outcome: meeting the minimal clinically important difference (MCID), a drop of at least 3 points in neck pain VAS at one year. In the imaging cohort, 194 of 250 patients (77.6%) met it. Each MRI measure was tested in a logistic model adjusted for surgical approach, age, sex, levels fused, myelopathy and radiculopathy. Odds ratios are per 1 SD and are for **meeting** the MCID.

| Research question | MRI measure | Adjusted OR (95% CI) | P |
|---|---|---|---|
| 1 | MFSS fatty infiltration | 1.02 (0.71–1.46) | 0.928 |
| **2** | **Deep flexor to deep extensor CSA ratio** | **0.64 (0.45–0.90)** | **0.010** |
| 3 | MFSS CSA asymmetry | 0.96 (0.71–1.29) | 0.778 |
| 4 | Extensor group CSA asymmetry | 1.02 (0.75–1.39) | 0.906 |

<sub>Bonferroni α = 0.0125 for the four research questions. Source: [`results/table2.csv`](results/table2.csv).</sub>

- **A higher flexor-to-extensor ratio went with lower odds of meeting the MCID.** In the lowest quartile of the ratio, 85.7% met it; in the highest, 71.4% (unadjusted P for trend = 0.060).
- **The ratio's odds ratio stayed between 0.50 and 0.64, with a 95% CI below 1, in every sensitivity analysis** ([`results/table3.csv`](results/table3.csv)): adjusting for baseline VAS, restricting to baseline VAS > 3, excluding outliers and QC failures, using a ≥50% VAS reduction as the outcome, recoding the combined ACDF/ACCF group, and putting all four measures in one model. The 2000-resample bootstrap CI was 0.42–0.91.
- **Fat and asymmetry measures were not associated with the outcome.**

These are associations from a secondary analysis, not evidence of cause. The full log is in [`results/results.txt`](results/results.txt).

## Quick start
```bash
git clone https://github.com/sidharthsreedar/Preoperative-Deep-Cervical-Muscle-Size-and-Neck-Pain-Improvement.git
cd Preoperative-Deep-Cervical-Muscle-Size-and-Neck-Pain-Improvement
pip install -r requirements.txt
python mmcsd_analysis.py
```
The run takes about 1 minute, mostly for the bootstrap, and needs only the files in `data/`. It writes to `results/`:
- `results.txt`: the full log, in the same order as the Statistical Analysis section.
- `table1.csv`, `table2.csv`, `table3.csv`.

The reported results were produced with Python 3.13, pandas 3.0, NumPy 2.5, SciPy 1.18 and statsmodels 0.15.

## Repository layout
```
.
├── mmcsd_analysis.py          ← start here: the complete statistical analysis
├── requirements.txt
├── data/                      clinical file, master dataset, Synapse file lists
├── results/                   output of mmcsd_analysis.py (log + Tables 1–3)
├── figures/                   Figure 2 script and image
├── segmentations/musclemap/   MuscleMap masks for all 250 patients
├── qc/                        segmentation QC: 250-page PDFs and the tools that made them
├── upstream/                  image-processing scripts and intermediate files (MRI → master dataset)
└── ethics/                    IRB exemption letter
```

| Path | Contents |
|---|---|
| [`mmcsd_analysis.py`](mmcsd_analysis.py) | Complete statistical analysis: Tables 1–3, model checks, outlier review, sensitivity and exploratory analyses |
| [`data/`](data) | `SPONDY_MASTER_DATASET.csv` (one row per patient, n = 277: clinical variables plus all MRI measures) and the original MMCSD clinical file `high_pain_text.xlsx`. See [`data/README.md`](data/README.md) |
| [`results/`](results) | Output of `mmcsd_analysis.py` |
| [`figures/`](figures) | `make_figure2_segmentation.py` and Figure 2 (PNG preview and PDF) |
| [`segmentations/musclemap/`](segmentations) | `<ID>/<ID>_dseg.nii.gz`: the automated muscle segmentations behind every muscle measure. See [`segmentations/README.md`](segmentations/README.md) |
| [`qc/`](qc) | Two 250-page PDFs for checking the segmentations by eye, plus the scripts and a browser rating page. See [`qc/README.md`](qc/README.md) |
| [`upstream/`](upstream) | How the imaging columns of the master dataset were made. See [`upstream/UPSTREAM.md`](upstream/UPSTREAM.md) |
| [`ethics/`](ethics) | Life West IRB determination of exemption |

## How the study works
1. **Images.** Preoperative axial T2-weighted MRI from the MMCSD (250 patients, 8–12 slices each).
2. **Segmentation.** [MuscleMap](https://github.com/MuscleMap/MuscleMap), an open-source deep-learning toolbox for quantitative muscle MRI (McKay et al., *J Imaging* 2024;10:262, doi:10.3390/jimaging10110262), labels seven cervical muscle groups on each side with its cervical model (Weber et al., *Sci Rep* 2021;11:16567, doi:10.1038/s41598-021-95972-x). Vertebral, disc and cord volumes came from TotalSegmentator MRI 2.13.0 (exploratory analyses only).
3. **Measurement.** Masks were converted to volume, cross-sectional area (CSA) and intramuscular fat per muscle ([`upstream/muscle_metrics/`](upstream/muscle_metrics)).
4. **Analysis.** `mmcsd_analysis.py` merges the measures with the clinical file and fits the models.

The analysis script re-derives age, VAS, syndrome, surgical approach and levels fused from the original repository file and checks them against the master dataset. Section 1 of the log reports 0 mismatches.

### Definitions (as coded)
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

## Segmentation quality control
Every muscle measure comes from an automated segmentation, so all 250 can be checked by eye. [`qc/`](qc) holds two PDFs with one page per patient. Each page shows every axial slice that contains MFSS or longus colli:

| File | What it shows |
|---|---|
| [`qc/T2_axial_MFSS_LC_outlines.pdf`](qc/T2_axial_MFSS_LC_outlines.pdf) | Slices with MFSS (teal, solid) and longus colli (coral, dashed) outlined |
| [`qc/T2_axial_plain.pdf`](qc/T2_axial_plain.pdf) | The same slices and crop with no outlines, for comparison |

The PDFs are about 40 MB each. GitHub may ask you to download them instead of showing a preview.

## Getting the MRI images
The T2 images are not stored here because they add about 500 MB. They are free to download from Synapse ([syn63903115](https://doi.org/10.7303/syn63903115)) after you create an account and accept the dataset's terms.

The Synapse folder holds 429 NIfTI files, axial and sagittal, and many share the same name, for example two files called `42.nii.gz`. [`data/axial_T2_synapse_files.csv`](data/axial_T2_synapse_files.csv) lists the exact 250 axial T2 files used here, matched by MD5 checksum, with their Synapse IDs. To download them with the Synapse Python client:
```python
import pandas as pd, synapseclient            # pip install synapseclient
syn = synapseclient.login(authToken="YOUR_SYNAPSE_TOKEN")
for sid in pd.read_csv("data/axial_T2_synapse_files.csv").synapse_id:
    syn.get(sid, downloadLocation="images/axial_T2")
```
The QC and figure scripts then run with `images/axial_T2` as the image folder and `segmentations/musclemap` as the mask folder.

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

## Data source and license
The MMCSD was collected at the First Medical Center of the Chinese PLA General Hospital (January 2019 to December 2022). It is described in:

> Yu QS, et al. A multi-modal and multi-view cervical spondylosis imaging dataset. *Sci Data*. 2025;12:1080. doi:10.1038/s41597-025-05403-z

Dataset: Yu QS, et al. MMCSD: Multi-modal and Multi-view Cervical Spondylosis Imaging Dataset. Synapse; 2024. doi:10.7303/syn63903115

The MMCSD is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The files in `data/`, the segmentations in `segmentations/`, the QC PDFs in `qc/` and the derived imaging measures are redistributed under the same license. Changes from the original: imaging measures and segmentations were added and the clinical variables were recoded, as described above. Code in this repository is under the MIT License (see [`LICENSE`](LICENSE)).

## Ethics
This analysis of de-identified public data was determined exempt by the Life Chiropractic College West Institutional Review Board on July 17, 2026, under 45 CFR 46.101(b), Exemption Category 4 (PIDN 2026-003.irb). The determination letter is in [`ethics/`](ethics); it lists the study under its working title, "Predictions of Surgical Failure in Cervical Spondylotic Myelopathy." The original MMCSD data collection was approved by the Chinese PLA General Hospital ethics committee (IRB S2024-144-01).

## Contact
Sidharth Sreedar
