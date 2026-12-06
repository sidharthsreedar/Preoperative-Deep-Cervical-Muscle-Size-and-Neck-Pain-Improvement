# Reconstruction check: MuscleMap masks to muscle CSVs

`rebuild_musclemap_metrics.py` was run on all 250 MuscleMap segmentations and the matching axial T2 images on the analysis workstation. `check_rebuild.py` then compared the output with the original `MUSCLEMAP_VOL_CSA.csv` and `MUSCLEMAP_IMF.csv`.

## Size measures (72 columns: volume, CSA, max CSA, slice count, asymmetry)
- Identical to 7 significant digits for all 250 patients (largest relative difference 7 × 10⁻⁸).
- The remaining difference is floating-point rounding of the voxel size.
- The label map (left = xxx1, right = xxx2), the CSA definition (mean area over slices containing the muscle), and the asymmetry formula are therefore confirmed.

## Intramuscular fat (14 per-muscle columns)
- **Method recovered exactly.** For every muscle the original denominator equals the voxel count after dropping zero-intensity voxels and voxels above the muscle's 99th percentile. Two-cluster k-means on the remaining intensities then gives the original values.
- **Values agree closely but not exactly.** k-means has a random start, and the original run's random seed was not saved.

| Comparison of per-muscle IMF | Median abs. difference | 95th percentile | Max | Identical |
|---|---|---|---|---|
| Rebuilt vs original | 0.001 | 0.007 | 0.079 | 18% |
| Rebuilt, seed 0 vs seed 1 (same script, 80 patients) | 0.000 | 0.006 | 0.038 | 55% |

The differences from the original are the same order as the run-to-run variation of k-means itself. Every IMF column correlates with the original at r ≥ 0.99. For mean MFSS IMF (Research Question 1), r = 0.9998 and the mean absolute difference is 0.002.

## Effect on study results (full analysis rerun with the rebuilt values)
- **Research Question 1, MFSS fatty infiltration:** OR 1.02 (0.71–1.46), P = 0.918; the original was P = 0.928.
- **Research Questions 2–4 and the component models:** identical, because they use size measures only.
- **Table 3:** Research Question 1 entries change by at most 0.01 in the OR; the Research Question 2–4 entries are identical.
- **Table 1:** median MFSS fatty infiltration is 0.225 rebuilt vs 0.223 original.
- **Exploratory IMF asymmetry indices:** remain null; the smallest P is 0.123, with a Bonferroni α of 0.0024.

No conclusion changes.
