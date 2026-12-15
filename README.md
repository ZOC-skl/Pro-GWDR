# Pro-GWDR

Selected R code for *Plasma proteomic atlas of incident glucose well-controlled diabetic retinopathy*.

[R code for Pro-GWDR.R](R%20code%20for%20Pro-GWDR.R) starts with analysis-ready data. Replace the `XXX` file names with your local files.

- GDES training and test sets contain baseline log2 NPX, clinical predictors, follow-up time (`time`) and incident DR (`dr`, 0/1). The panel lists all protein columns in `pro`.
- The training interval file contains `id`, `tstart`, `tstop`, `event`, `mean_hba1c` and `cv_hba1c`. Only information available at the start of each interval contributes to HbA1c summaries.
- LOVE uses fixed predictions and four-year outcomes. Imaging files use harmonized protein names and cohort-standardized baseline levels, with one row per visit in GDES and one row per participant in HOPE and UKB.

The two models use illustrative settings and a fixed training-derived protein panel. Participant data, fitted models and the full tuning grids are excluded.
