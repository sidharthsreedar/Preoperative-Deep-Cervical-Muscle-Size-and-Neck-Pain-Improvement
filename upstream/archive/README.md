# Archive: earlier working files (not used)

These CSVs were in the original image-processing folder (TRASAG) on the analysis workstation. They come from earlier stages of the project and are kept only as a record. **Do not use them for analysis.** Use [`data/SPONDY_MASTER_DATASET.csv`](../../data/SPONDY_MASTER_DATASET.csv).

| File | What it is | Why it is not used |
|---|---|---|
| `COMPLETE_RESEARCH_ATLAS.csv` | Early merge of TotalSegmentator volumes with clinical columns | Superseded by the master dataset. Clinical columns are filled for only 46 of 277 patients, and its `Gender_Label` is the earlier, reversed label |
| `Lumped_PreOp_Research_Data.csv` | Early labeled clinical file with an `Outcome` column | `Outcome` is an older responder definition, not the MCID used in the study. Same `Gender_Label` issue |
| `Non_Responders_Enriched.csv` | Subset of patients labeled non-responders under the older definition | Same older outcome definition |
