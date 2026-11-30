# =============================================================================
# PS3 - Replication of Nunn & Wantchekon (2011, AER)
# Script 02: IV results -> Tables 5 and 6 of the paper (= Table 2 of our report)
#
# Instrument: historical distance of the ethnic group from the coast (distsea).
# For each of the five trust measures we estimate:
#   - 2SLS with the Table 5 controls (baseline IV)
#   - OLS on exactly the same sample (for the comparison with IV)
#   - 2SLS adding the Table 6 controls (fishing, distance to Saharan trade)
#   - the first stage, its F-statistic and a Hausman test (baseline IV)
# Run from the project root, either via 00_master.R or on its own.
# =============================================================================

# Run once: install.packages(c("haven", "AER", "sandwich"))
library(haven)     # read Stata .dta files
library(AER)       # ivreg(): two-stage least squares
library(sandwich)  # clustered standard errors

data_path <- "data/Nunn_Wantchekon_AER_2011.dta"
out_dir   <- "output"
dir.create(out_dir, showWarnings = FALSE)

df <- zap_labels(read_dta(data_path))

# ---- 1. Controls --------------------------------------------------------------
# Baseline controls of Tables 1-2 (individual, district, country fixed effects)
baseline_controls <- paste(
  "age + age2 + male + urban_dum",
  "+ factor(education) + factor(occupation) + factor(religion) + factor(living_conditions)",
  "+ district_ethnic_frac + frac_ethnicity_in_district",
  "+ factor(isocode)"
)
# Ethnicity-level colonial controls and colonial population density (Table 3 of
# the paper), which the IV tables add to the baseline controls
colonial_controls <- paste(
  "malaria_ecology + total_missions_area + explorer_contact + railway_contact",
  "+ cities_1400_dum + factor(v30) + v33 + ln_init_pop_density"
)
# Additional controls of Table 6: reliance on fishing, distance to Saharan trade
t6_controls <- "fishing + dist_Saharan_node + dist_Saharan_line"

W5 <- paste(baseline_controls, "+", colonial_controls)   # Table 5
W6 <- paste(W5, "+", t6_controls)                          # Table 6

outcomes <- c("trust_relatives", "trust_neighbors", "trust_local_council",
              "intra_group_trust", "inter_group_trust")

# Two-way clustered variance (ethnic group and district), Cameron-Gelbach-Miller:
#   V = V_ethnic + V_district - V_(ethnic x district), with type = "HC1".
# - OLS models: with the eigenvalue fix (fix = TRUE), as the authors' Stata
#   routine cgmreg does; this reproduces the OLS SEs of the paper exactly.
# - IV models: without the eigenvalue fix (fix = FALSE); this reproduces the SEs
#   of Table 5 of the paper exactly (with the fix, three of them would be 0.001
#   larger).
vcov_2way    <- function(m) vcovCL(m, cluster = ~ murdock_name + district,
                                   type = "HC1", multi0 = FALSE, fix = TRUE)
vcov_2way_iv <- function(m) vcovCL(m, cluster = ~ murdock_name + district,
                                   type = "HC1", multi0 = FALSE, fix = FALSE)
se_of <- function(V, x) sqrt(V[x, x])

# Keep only the rows without missing values in the variables of the model
sample_for <- function(f) {
  vars <- unique(c(all.vars(f), "murdock_name", "district"))
  df[complete.cases(df[, vars]), ]
}

# ---- 2. Estimation ------------------------------------------------------------
run_iv <- function(y) {
  # (a) Baseline IV (Table 5): x = ln_export_area, z = distsea
  f5 <- as.formula(paste(y, "~ ln_export_area +", W5, "| distsea +", W5))
  d5 <- sample_for(f5)
  iv5 <- ivreg(f5, data = d5)

  # (b) OLS on the same sample, for the comparison with IV
  ols <- lm(as.formula(paste(y, "~ ln_export_area +", W5)), data = d5)

  # (c) First stage: ln_export_area on distsea and all controls
  fs <- lm(as.formula(paste("ln_export_area ~ distsea +", W5)), data = d5)
  # F-statistic of the excluded instrument (one instrument: F = t^2), with
  # standard errors clustered by ethnic group; this reproduces the F reported
  # in Table 5 of the paper
  V_fs_eth <- vcovCL(fs, cluster = ~ murdock_name, type = "HC1")
  F_stat   <- unname(coef(fs)["distsea"]^2 / V_fs_eth["distsea", "distsea"])

  # (d) Hausman test (control-function version): add the first-stage residual
  # to the OLS regression; if its coefficient is zero, OLS is consistent.
  d5$v_hat <- resid(fs)
  cf <- lm(as.formula(paste(y, "~ ln_export_area + v_hat +", W5)), data = d5)
  t_2way <- coef(cf)["v_hat"] / se_of(vcov_2way(cf), "v_hat")
  t_eth  <- coef(cf)["v_hat"] / se_of(vcovCL(cf, cluster = ~ murdock_name, type = "HC1"), "v_hat")

  # (e) IV with the additional Table 6 controls
  f6 <- as.formula(paste(y, "~ ln_export_area +", W6, "| distsea +", W6))
  iv6 <- ivreg(f6, data = sample_for(f6))

  data.frame(
    outcome      = y,
    iv_coef      = unname(coef(iv5)["ln_export_area"]),
    iv_se        = se_of(vcov_2way_iv(iv5), "ln_export_area"),
    ols_coef     = unname(coef(ols)["ln_export_area"]),
    ols_se       = se_of(vcov_2way(ols), "ln_export_area"),
    iv_t6_coef   = unname(coef(iv6)["ln_export_area"]),
    iv_t6_se     = se_of(vcov_2way_iv(iv6), "ln_export_area"),
    fs_coef      = unname(coef(fs)["distsea"]),
    fs_se        = se_of(vcov_2way(fs), "distsea"),
    fs_F         = F_stat,
    hausman_p    = unname(2 * pnorm(-abs(t_2way))),   # two-way clustering (reported)
    hausman_p_eth = unname(2 * pnorm(-abs(t_eth))),   # ethnic clustering only
    N            = nobs(iv5)
  )
}

table_iv <- do.call(rbind, lapply(outcomes, run_iv))
cat("\n===== IV RESULTS (Tables 5 and 6 of the paper) =====\n")
print(table_iv, digits = 3)

# ---- 3. Comparison with the published numbers -----------------------------------
paper <- data.frame(
  outcome      = outcomes,
  iv_paper     = c(-0.190, -0.245, -0.221, -0.251, -0.174),
  iv_se_paper  = c( 0.067,  0.070,  0.060,  0.088,  0.080),
  iv_t6_paper  = c(-0.172, -0.271, -0.262, -0.254, -0.189),
  iv_t6_se_paper = c(0.076, 0.088,  0.075,  0.109,  0.103),
  F_paper      = c(26.9, 26.8, 27.4, 27.1, 27.0),
  hausman_paper = c(0.88, 0.53, 0.09, 0.44, 0.41),
  N_paper      = c(16709, 16679, 15905, 16636, 16473)
)
cmp <- merge(paper, table_iv, by = "outcome", sort = FALSE)
cat("\n===== Our IV results vs. the paper =====\n")
print(data.frame(
  outcome     = cmp$outcome,
  iv          = round(cmp$iv_coef, 3),   iv_paper = cmp$iv_paper,
  se          = round(cmp$iv_se, 3),     se_paper = cmp$iv_se_paper,
  iv_t6       = round(cmp$iv_t6_coef, 3), iv_t6_paper = cmp$iv_t6_paper,
  se_t6       = round(cmp$iv_t6_se, 3),  se_t6_paper = cmp$iv_t6_se_paper,
  F           = round(cmp$fs_F, 1),      F_paper = cmp$F_paper,
  hausman     = round(cmp$hausman_p, 2), hausman_eth = round(cmp$hausman_p_eth, 2),
  hausman_paper = cmp$hausman_paper,
  N           = cmp$N,                   N_paper = cmp$N_paper
))
# Note: coefficients, first stage, F, N and the Table 5 SEs match the paper.
# One Table 6 SE differs by 0.002 (local council: 0.077 vs 0.075). The Hausman p-values match the paper
# exactly when the test is clustered by ethnic group only (hausman_eth); our
# report shows the two-way clustered version (hausman), which differs by 0.01.

write.csv(table_iv, file.path(out_dir, "table5_6_iv.csv"), row.names = FALSE)
cat("\nDone. IV table saved in:", file.path(out_dir, "table5_6_iv.csv"), "\n")
