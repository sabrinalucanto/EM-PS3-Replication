# Replication code – Nunn & Wantchekon (2011), "The Slave Trade and the Origins of Mistrust in Africa"

Problem Set 3, Empirical Methods (UZH, HS 2026).
Giovio Gianluca, Moretti Alessandro, Nespoli Edoardo, Lucanto Sabrina.

## How to run

1. Open `EM_PS3.Rproj` in RStudio. This sets the working directory to this folder.
2. Run `00_master.R`. From a terminal you can also type `Rscript 00_master.R` inside this folder.

The master script installs any missing packages and runs the three scripts in order. It saves all tables and figures in `output/`. The whole run takes about 6 minutes.

All paths are relative to this folder, and no script modifies the data.

## Folder structure

```
EM_PS3/
  00_master.R                      runs everything, in order
  EM_PS3.Rproj                     RStudio project (sets the working directory)
  README.md                        this file
  data/
    Nunn_Wantchekon_AER_2011.dta   original data from the authors' replication package (unchanged)
  scripts/
    01_ols_tables1_2.R             OLS: Tables 1-2 of the paper
    02_iv_tables5_6.R              IV: Tables 5-6 of the paper
    03_extension.R                 our extension and robustness checks
  output/                          created by the scripts
```

## Which script produces what

| In our report | Script | Output file(s) |
|---|---|---|
| Table 1 (Table 2 of the paper) and Section 3.1 | `01_ols_tables1_2.R` | `table2_ols.csv`; Table 1 of the paper: `table1_ols.csv` |
| Figure 1 (binned scatter) | `01_ols_tables1_2.R` | `figure1_binscatter_points.csv` (the 20 points drawn in the report), `figure1_binscatter_neighbors.pdf` |
| Table 2 (Tables 5-6 of the paper) and Section 3.3 | `02_iv_tables5_6.R` | `table5_6_iv.csv` |
| Table 3 (IV with geographic controls, AR sets, first-stage F, partial R2) | `03_extension.R` | `table3_extension_iv.csv`, `table3_first_stage.csv` |
| Section 5.2: OLS with quadratic geography (−12% to −31%) | `03_extension.R` | `ols_quadratic_geography.csv` |
| Section 5.2: leave one country out (81 regressions per method) | `03_extension.R` | `leave_one_country_out.csv` |
| Not in the report (extra) | `01_ols_tables1_2.R` | `extra_coefplot_table2.pdf` |

Each script also prints its results in the console, together with the published values for comparison.

## Software

The outputs were produced with **R 4.3.3** and these packages: haven 2.5.4, sandwich 3.1-0, lmtest 0.9-40, AER 1.2-12 and ggplot2 3.4.4. The exact versions of a run are saved in `output/sessionInfo.txt`.

No random numbers are used, so no seed is needed.

## Notes on the estimation

- **Samples.** Each regression uses the observations without missing values in its variables, as Stata does. Our N matches the paper in all regressions.
- **Two-way clustered standard errors.** Errors are clustered by ethnic group (`murdock_name`) and district (`district`), following Cameron, Gelbach and Miller. The two-way variance matrix has negative eigenvalues in this sample. For OLS, the authors' Stata routine `cgmreg` sets them to zero, and we do the same with `vcovCL(..., multi0 = FALSE, fix = TRUE)`.
- **Standard errors for OLS and IV.** All models use `type = "HC1"`.
  - OLS models apply the eigenvalue fix, as `cgmreg` does. This reproduces all OLS standard errors of the paper exactly.
  - IV models do not apply the fix. The authors' `trust_IV_Tables5_6.do` builds the two-way variance by hand as V_ethnic + V_district − V_intersection, without the fix. With this choice our IV standard errors are identical to the authors' Stata log for all ten regressions of Tables 5 and 6.
  - The only gap with the published tables is Table 6, column 3: the paper prints 0.075, while the authors' own log reports 0.0765 (our value: 0.077). This is a misprint in the paper, not a difference in the estimation.
- **Hausman test.** We use the control-function version: we add the first-stage residual to the OLS regression and test its coefficient.
  - The authors' code does not include the test.
  - With two-way clustering, as reported, two p-values differ from the paper by 0.01.
  - With clustering by ethnic group only, they match the paper exactly (column `hausman_p_eth`).
- **Anderson–Rubin sets.** For each candidate value b0 we test whether the instrument predicts y − b0·x, with two-way clustered errors and HC1. With one instrument the set of non-rejected values solves a quadratic inequality, so we compute its bounds exactly instead of using a grid.

## Data

Nunn, N., & Wantchekon, L. (2011). Replication data for: The slave trade and the origins of mistrust in Africa. American Economic Association / ICPSR, openICPSR project 112479. https://doi.org/10.3886/E112479V1
