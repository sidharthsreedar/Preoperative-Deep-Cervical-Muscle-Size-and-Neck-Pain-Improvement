# Segmentation quality control

Every muscle measure in this study comes from an automated MuscleMap segmentation. The files here let anyone check those segmentations by eye.

## The PDFs (start here)
| File | Pages | What each page shows |
|---|---|---|
| [`T2_axial_MFSS_LC_outlines.pdf`](T2_axial_MFSS_LC_outlines.pdf) | Cover + 250 patients | Every axial slice that contains MFSS or longus colli, with the MuscleMap outlines drawn on |
| [`T2_axial_plain.pdf`](T2_axial_plain.pdf) | Cover + 250 patients | The same slices and crop with no outlines |

- **Outlines:** teal solid line = MFSS (multifidus + semispinalis cervicis, the deep extensors, labels 1111/1112). Coral dashed line = longus colli (the deep flexors, labels 1151/1152). These are the two muscle groups in the flexor-to-extensor ratio.
- **Layout:** one page per patient, in patient ID order. Page *n* + 1 of one PDF matches page *n* + 1 of the other, so you can flip between them.
- **Orientation:** radiological convention (patient right on viewer left), anterior up, 100 × 100 mm field per slice, 10 mm scale bar. Slice numbers are the file's slice index, 1 = most inferior.
- **Size:** about 40 MB each. If GitHub won't preview them, use the **Download** button.

## Rating the segmentations
| File | Purpose |
|---|---|
| [`make_qc_overlays.py`](make_qc_overlays.py) | Makes one JPEG per patient (plain slices above outlined slices, `<ID>_qc.jpg`) for rating |
| [`qc_rater.html`](qc_rater.html) | Open in a browser, choose the folder of `<ID>_qc.jpg` images, and rate MFSS and longus colli as good / minor / major error for each patient. Exports a CSV |

## Rebuilding the PDFs
[`make_muscle_qc_pdfs.py`](make_muscle_qc_pdfs.py) makes both PDFs. It needs the axial T2 images (see [Getting the MRI images](../README.md#getting-the-mri-images)) and the masks in [`../segmentations/musclemap`](../segmentations/musclemap). From the repository root:
```bash
pip install nibabel numpy scipy matplotlib img2pdf
python qc/make_muscle_qc_pdfs.py render   --trasag images/axial_T2 --masks segmentations/musclemap --scratch qc_pages
python qc/make_muscle_qc_pdfs.py assemble --scratch qc_pages --out qc
```
