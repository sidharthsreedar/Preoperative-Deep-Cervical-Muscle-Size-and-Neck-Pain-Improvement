# Upstream processing: from MRI to the master dataset

These are the image-processing scripts found on the analysis workstation (Windows, Python 3.12.7 virtual environment). They are included as they exist on disk, unedited. Hard-coded paths point to the original workstation folders.

## Software versions (from the processing environment)
| Tool | Version |
|---|---|
| Python | 3.12.7 |
| TotalSegmentator | 2.13.0 |
| nnU-Net v2 | 2.7.0 |
| PyTorch | 2.6.0 (CUDA 12.4) |
| MuscleMap | GitHub install (MuscleMap/MuscleMap); repository version.txt = 1.3; installed package metadata = 2.0 |
| MONAI | 1.3.2 |
| nibabel | 5.4.2 |

## Master dataset columns and where they come from
| Columns in SPONDY_MASTER_DATASET.csv | Source | Script in this folder |
|---|---|---|
| Age, sex, VAS, syndrome, approach, levels | MMCSD repository clinical file (`data/high_pain_text.xlsx`) | Re-derived and checked in `mmcsd_analysis.py` (0 mismatches) |
| Canal and cord measures: `mean_occupation_ratio`, `global_occupation_ratio`, `n_compressed_positions`, `min/mean_canal_diam_mm`, `cord_volume_mm3`, `total_canal_vol_mm3`, `MSCC_p95` | `extract_mscc_final4.py` (cord label 10, canal label 11, compression threshold 0.67), run on the `{ID}.nii.gz` files in the TRASAG folder | `canal_measures/`. Its output `mscc_final4.csv` matches the master dataset exactly for all 250 patients. |
| Muscle volume, CSA, and intramuscular fat for 7 muscle groups (`Vol_*`, `CSA_*`, `IMF_*`, `asym_*`) | MuscleMap segmentations (`{ID}_dseg.nii.gz`, 250 patients) plus the axial T2 images (`{ID}.nii.gz`) | The original conversion script was not saved. It was reconstructed in `muscle_metrics/rebuild_musclemap_metrics.py` and checked on all 250 patients: size measures are identical, and IMF matches within k-means run-to-run variation. Study results are unchanged. See `muscle_metrics/RESULTS.md`. |
| Total vertebral, disc and cord volumes (`Total_*_Vol_mm3`, per-level `Vol_*`) | TotalSegmentator | **The extraction script for these volumes was not found.** The TotalSegmentator batch scripts below ran on the sagittal series (`vertebrae_mr`: 176 OK; `total_mr`: 179 OK), so they do not account for the 250 patients with volumes in the master dataset. |

## Intermediate files (`intermediate_files/`)
These are the files that were merged to build the master dataset. Every shared column matches the master exactly:
- `MUSCLEMAP_VOL_CSA.csv`: 250 patients, 72 muscle volume and CSA columns, 0 mismatches.
- `MUSCLEMAP_IMF.csv`: 250 patients, 24 intramuscular fat columns, 0 mismatches.
- `FINAL_MASSIVE_RESEARCH_DATABASE.csv`: TotalSegmentator vertebral, disc and cord volumes, 0 mismatches. Its `Age` column is filled for only 46 patients and was not used; age comes from the repository file.
- `Analysis_of_the_Cohort.csv`: an earlier labeled clinical file. Its `Outcome` column (Responder/Non-Responder) is an older outcome definition and is not the MCID used here. Its `Gender_Label` is the reverse of the repository codebook (see README, open issue 1).

The chain from these CSVs to the results is fully traceable. The mask-to-CSV step for the muscle measures has been reconstructed and verified (`muscle_metrics/`).

## TotalSegmentator runs (`totalsegmentator_runs/`)
- `run_totalseg_mr.py`: `TotalSegmentator -ta vertebrae_mr -ml` on sagittal T2 series, with log.
- `run_totalseg_totalmr.py`: `TotalSegmentator -ta total_mr -ml` on sagittal T2 series, with log.
- `remap2.py`: remaps the total_mr labels (vertebrae, discs, cord) for the CervAI-X pipeline. The CervAI-X outputs were **not** used for the reported results.

## Not used for the reported results
- `canal_measures/earlier_versions/`: earlier canal-measure scripts (`extract_mscc.py`, `extract_mscc_v3.py`, `extract_mscc_sagittal.py`) and the output of the first version (`mscc_results.csv`). They produced values that are not in the master dataset. The CervAI-X `MSCC.py` was not used either.
- `archive/`: earlier working CSVs from the original TRASAG folder. See [`archive/README.md`](archive/README.md).

## Folder map
| Folder | Contents |
|---|---|
| `canal_measures/` | `extract_mscc_final4.py`, its output `mscc_final4.csv` (in the master dataset), `debug_axes.py`, and `earlier_versions/` (not used) |
| `muscle_metrics/` | Reconstructed MuscleMap mask-to-CSV script, its output, and the check against the originals (`RESULTS.md`) |
| `intermediate_files/` | The CSVs merged into the master dataset |
| `totalsegmentator_runs/` | TotalSegmentator batch scripts and logs |
| `archive/` | Earlier working files, kept for the record only |
