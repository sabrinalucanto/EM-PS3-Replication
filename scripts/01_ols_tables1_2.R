# =============================================================================
# PS3 - Replication of Nunn & Wantchekon (2011, AER)
# "The Slave Trade and the Origins of Mistrust in Africa"
# Script 01: OLS results -> Tables 1 and 2 of the paper
#            (= Table 1 and Figure 1 of our report)
#
# Run from the project root, either via 00_master.R or on its own.
# Folder structure expected (open EM_PS3.Rproj in the project root):
#   data/Nunn_Wantchekon_AER_2011.dta    <- original data from the replication package
#   output/                               <- tables and figures are saved here
# =============================================================================

# ---- 0. Packages ------------------------------------------------------------
# Run once: install.packages(c("haven", "sandwich", "lmtest", "ggplot2"))
library(haven)     # read Stata .dta files
library(sandwich)  # clustered standard errors (one-way and two-way)
library(lmtest)    # coeftest(): coefficient table with a chosen vcov
library(ggplot2)   # figures

# Path to the data (relative path, so the script runs on every computer)
args      <- commandArgs(trailingOnly = TRUE)
data_path <- if (length(args) > 0) args[1] else "data/Nunn_Wantchekon_AER_2011.dta"
out_dir   <- if (length(args) > 1) args[2] else "output"
dir.create(out_dir, showWarnings = FALSE)

# ---- 1. Load data -----------------------------------------------------------
df <- read_dta(data_path)
df <- zap_labels(df)   # drop Stata value labels, keep plain numbers/strings
cat("Observations in the raw data:", nrow(df), "\n")

# ---- 2. Controls (exactly as in the authors' do-file) ------------------------
# Individual controls: age, age^2, male, urban + fixed effects (dummies) for
# education, occupation, religion and living conditions.
# District controls: ethnic fractionalization of the district and share of the
# district that belongs to the respondent's own ethnic group.
# Country fixed effects: factor(isocode).
baseline_controls <- paste(
  "age + age2 + male + urban_dum",
  "+ factor(education) + factor(occupation) + factor(religion) + factor(living_conditions)",
  "+ district_ethnic_frac + frac_ethnicity_in_district",
  "+ factor(isocode)"
)

# Helper: run one OLS regression and return the coefficient of interest with
# (a) SEs clustered by ethnic group and (b) two-way clustered SEs
# (ethnic group AND district), which is what the paper reports in Table 2.
run_ols <- function(y, x, data) {
  f <- as.formula(paste(y, "~", x, "+", baseline_controls))
  # keep only rows with no missing values in the variables used,
  # so that the clustering variables line up with the estimation sample
  vars <- c(all.vars(f), "murdock_name", "district")
  d    <- data[complete.cases(data[, vars]), ]
  m    <- lm(f, data = d)

  # One-way clustering by ethnic group (square brackets in Table 1)
  v_eth <- vcovCL(m, cluster = ~ murdock_name, type = "HC1")
  # Two-way clustering by ethnic group and district (round brackets).
  # Cameron-Gelbach-Miller: V = V_ethnic + V_district - V_intersection.
  # This difference of matrices can have negative eigenvalues (here it does).
  # The authors' Stata command (cgmreg) then sets negative eigenvalues to zero
  # ("eigenvalue fix"); fix = TRUE does exactly the same in R.
  v_two <- vcovCL(m, cluster = ~ murdock_name + district, type = "HC1",
                  multi0 = FALSE, fix = TRUE)

  data.frame(
    outcome   = y,
    regressor = x,
    coef      = unname(coef(m)[x]),
    se_ethnic = sqrt(v_eth[x, x]),
    se_twoway = sqrt(v_two[x, x]),
    N         = nobs(m),
    n_ethnic  = length(unique(d$murdock_name)),
    n_distr   = length(unique(d$district)),
    R2        = summary(m)$r.squared
  )
}

# ---- 3. Table 1: trust of neighbors on six slave-export measures -------------
# Columns 1-3: exports in levels (total, per area, per historical population)
# Columns 4-6: ln(1 + same measures), to reduce the skewness of the variable
t1_regressors <- c("exports", "export_area", "export_pop",
                   "ln_exports", "ln_export_area", "ln_export_pop")
table1 <- do.call(rbind, lapply(t1_regressors, function(x)
  run_ols("trust_neighbors", x, df)))
cat("\n===== TABLE 1 (dependent variable: trust of neighbors) =====\n")
print(table1, digits = 3)

# ---- 4. Table 2: five trust measures on ln(1 + exports/area) -----------------
t2_outcomes <- c("trust_relatives", "trust_neighbors", "trust_local_council",
                 "intra_group_trust", "inter_group_trust")
table2 <- do.call(rbind, lapply(t2_outcomes, function(y)
  run_ols(y, "ln_export_area", df)))
cat("\n===== TABLE 2 (regressor: ln(1 + exports/area)) =====\n")
print(table2, digits = 3)

# ---- 5. Comparison with the published numbers --------------------------------
# Published values typed in from the paper (Table 2, coefficient and two-way SE)
paper_t2 <- data.frame(
  outcome     = t2_outcomes,
  coef_paper  = c(-0.133, -0.159, -0.111, -0.144, -0.097),
  se_paper    = c( 0.037,  0.034,  0.021,  0.032,  0.028),
  N_paper     = c(20062, 20027, 19733, 19952, 19765)
)
comparison <- merge(paper_t2, table2[, c("outcome", "coef", "se_twoway", "N")],
                    by = "outcome", sort = FALSE)
comparison$coef_diff <- round(comparison$coef - comparison$coef_paper, 3)
cat("\n===== Our results vs. the paper (Table 2) =====\n")
print(comparison, digits = 3)

# Save tables as CSV (also useful later for the PS4 website)
write.csv(table1, file.path(out_dir, "table1_ols.csv"), row.names = FALSE)
write.csv(table2, file.path(out_dir, "table2_ols.csv"), row.names = FALSE)

# ---- 6. Extra figure (not in the report): coefficient plot of Table 2 --------
# One point per trust measure, with 95% confidence interval (two-way SEs).
table2$label <- c("Relatives", "Neighbors", "Local council",
                  "Own ethnic group", "Other ethnic groups")
table2$label <- factor(table2$label, levels = rev(table2$label))
fig1 <- ggplot(table2, aes(x = coef, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  # horizontal error bars (geom_errorbarh is deprecated since ggplot2 4.0)
  geom_errorbar(aes(xmin = coef - 1.96 * se_twoway,
                    xmax = coef + 1.96 * se_twoway),
                width = 0.2, orientation = "y") +
  geom_point(size = 2.5) +
  labs(x = "Effect of ln(1 + slave exports / area) on trust (OLS, 95% CI)",
       y = "Trust in ...") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "extra_coefplot_table2.pdf"), fig1, width = 7, height = 4)

# ---- 7. Figure 1 of the report: binned scatter after partialling out controls
# Frisch-Waugh-Lovell (same idea as PS2): regress both trust and slave exports on
# all controls, keep the residuals, and plot residual trust against residual
# exports. The slope of this cloud is exactly the OLS coefficient (-0.159).
f_y <- as.formula(paste("trust_neighbors ~", baseline_controls))
f_x <- as.formula(paste("ln_export_area ~",  baseline_controls))
vars <- c(all.vars(f_y), "ln_export_area")
d    <- df[complete.cases(df[, vars]), ]
d$res_y <- resid(lm(f_y, data = d))
d$res_x <- resid(lm(f_x, data = d))

# 20 equal-sized bins of residual exports; average both residuals within each bin
d$bin <- cut(d$res_x, breaks = quantile(d$res_x, probs = seq(0, 1, 0.05)),
             include.lowest = TRUE)
binned <- aggregate(cbind(res_x, res_y) ~ bin, data = d, FUN = mean)
slope  <- coef(lm(res_y ~ res_x, data = d))["res_x"]
cat("\nFWL slope (should equal the Table 1 col. 5 coefficient):", round(slope, 3), "\n")
# The report draws Figure 1 in LaTeX (pgfplots) from these 20 points
write.csv(binned[, c("res_x", "res_y")], file.path(out_dir, "figure1_binscatter_points.csv"),
          row.names = FALSE)

fig2 <- ggplot(binned, aes(x = res_x, y = res_y)) +
  geom_point(size = 2.5) +
  geom_abline(intercept = 0, slope = slope, linetype = "dashed") +
  labs(x = "ln(1 + slave exports / area), residualized",
       y = "Trust in neighbors, residualized") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "figure1_binscatter_neighbors.pdf"), fig2, width = 7, height = 4.5)

cat("\nDone. Tables and figures saved in:", out_dir, "\n")
