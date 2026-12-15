# Pro-GWDR

Selected R analyses for *Plasma proteomic atlas of incident glucose well-controlled diabetic retinopathy*.

[R code for Pro-GWDR.R](R%20code%20for%20Pro-GWDR.R) covers three analyses from the Guangzhou Diabetic Eye Study (GDES).

- **Protein associations** (Figure 2 and Table S4). Adjusted Cox models estimate hazard ratios per training-set standard deviation. Discovery uses Benjamini–Hochberg correction across the full training panel. Test-set P values are nominal.
- **Baseline abundance** (Figure S3 and Table S27). The script compares mean log₂ NPX between incident GW-DR and GW-NDR, with Welch confidence intervals and two-sided Mann–Whitney tests. It adjusts P values across all proteins before reporting the discovery subset.
- **Prediction** (selected measures from Tables 2, 3 and S17). For one clinical comparator at a time, the script evaluates fixed six-year probabilities in the held-out test set. It reports C-indices, a paired DeLong test, a stratified paired bootstrap interval for the change in C-index, IDI and category-free NRI.

This subset does not include participant data, cohort preparation, model training, tuning or fitted models.

## Run the example

Install the R packages once with `install.packages(c("haven", "survival", "pROC", "writexl"))`. Run the following command in the script directory.

```sh
Rscript "R code for Pro-GWDR.R" --demo
```

The example generates synthetic observations and illustrative probabilities in memory. It writes aggregate results to `Pro-GWDR_demo.xlsx`. These values do not represent study findings.

## Run with your own data

Place `GDES_GWDR.dta` in the working directory and run the command without `--demo`. Use one row per eligible participant, complete baseline measurements and a fixed training/test split.

| Columns | Definition |
| --- | --- |
| `id`, `split` | Unique study key and group (`train` or `test`) |
| `time`, `dr` | Years to first detected DR or last gradable visit, and incident DR within six years (1 for event, 0 otherwise) |
| `age`, `sex`, `smoking`, `sbp`, `hba1c`, `dmdura_year` | Baseline age and diabetes duration in years, categorical sex and smoking status, systolic blood pressure in mmHg and HbA1c in percent |
| `npx_*` | One column per protein in the full quality-controlled panel, on the original log₂ NPX scale before standardization |
| `p_clinical`, `p_pro_gwdr`, `p_combined` | Optional six-year probabilities from the clinical, protein-only and combined models, respectively. Supply all three for every test participant or omit all three columns. |

The script writes summary tables to `Pro-GWDR_results.xlsx` and preserves existing workbooks. It assumes that outcome status is known for all participants through six years.
