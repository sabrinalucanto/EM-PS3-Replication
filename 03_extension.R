# =============================================================================
# PS3 - Replication of Nunn & Wantchekon (2011, AER)
# Script 03: our extension and robustness checks (= Section 5 / Table 3 of the report)
#
#   Part A: IV of Table 5 with flexible geographic controls (Table 3 of the report)
#           - rows (1)-(4): baseline, + lat/long, + quadratic, + Table 6 controls
#           - two-way clustered SEs and Anderson-Rubin (AR) 95% confidence sets
#           - first-stage F and partial R2 of the instrument
#   Part B: baseline OLS with the quadratic geographic controls
#   Part C: leave-one-country-out for the baseline OLS and IV
# Run from the project root, either via 00_master.R or on its own (~5 minutes).
# =============================================================================

# Run once: install.packages(c("haven", "AER", "sandwich"))
library(haven)     # read Stata .dta files
library(AER)       # ivreg(): two-stage least squares
library(sandwich)  # clustered standard errors

data_path <- "data/Nunn_Wantchekon_AER_2011.dta"
out_dir   <- "output"
dir.create(out_dir, showWarnings = FALSE)

df <- zap_labels(read_dta(data_path))

# ---- 1. Controls and specifications -----------------------------------------
baseline_controls <- paste(
  "age + age2 + male + urban_dum",
  "+ factor(education) + factor(occupation) + factor(religion) + factor(living_conditions)",
  "+ district_ethnic_frac + frac_ethnicity_in_district",
  "+ factor(isocode)"
)
colonial_controls <- paste(
  "malaria_ecology + total_missions_area + explorer_contact + railway_contact",
  "+ cities_1400_dum + factor(v30) + v33 + ln_init_pop_density"
)
t6_controls <- "fishing + dist_Saharan_node + dist_Saharan_line"
# Latitude and longitude of the centroid of the ethnic group's homeland
geo_linear    <- "centroid_lat + centroid_long"
# Full quadratic polynomial: squares and interaction
geo_quadratic <- paste(geo_linear,
                       "+ I(centroid_lat^2) + I(centroid_long^2) + I(centroid_lat * centroid_long)")

W5 <- paste(baseline_controls, "+", colonial_controls)   # controls of Table 5
specs <- list(
  "(1) Baseline"      = W5,
  "(2) + lat., long." = paste(W5, "+", geo_linear),
  "(3) + quadratic"   = paste(W5, "+", geo_quadratic),
  "(4) (3) + Table 6" = paste(W5, "+", geo_quadratic, "+", t6_controls)
)
outcomes <- c("trust_relatives", "trust_neighbors", "trust_local_council",
              "intra_group_trust", "inter_group_trust")

# Two-way clustered variance, type = "HC1" (see scripts 01 and 02):
# with the eigenvalue fix for OLS models (as cgmreg), without it for IV models
vcov_2way    <- function(m) vcovCL(m, cluster = ~ murdock_name + district,
                                   type = "HC1", multi0 = FALSE, fix = TRUE)
vcov_2way_iv <- function(m) vcovCL(m, cluster = ~ murdock_name + district,
                                   type = "HC1", multi0 = FALSE, fix = FALSE)
se_of <- function(V, x) sqrt(V[x, x])
sample_for <- function(data, f) {
  vars <- unique(c(all.vars(f), "murdock_name", "district"))
  data[complete.cases(data[, vars]), ]
}

# ---- 2. Anderson-Rubin confidence set -----------------------------------------
# The AR set collects all values b0 for which we cannot reject H0: beta = b0.
# For each b0 we regress (y - b0 * x) on the instrument (after partialling out
# the controls, Frisch-Waugh-Lovell) and test whether the instrument's
# coefficient is zero with a two-way clustered t-test. This test stays valid
# even if the instrument is weak.
# This is an OLS regression, so we use the OLS variance (HC1): since the
# residualized regression has only one regressor, we multiply its variance by
# (N-1)/(N-K), with K = number of coefficients of the full regression, which
# gives exactly the HC1 variance of (y - b0*x) on z and all controls.
# With one instrument the coefficient is linear in b0 and its variance is
# quadratic in b0, so the set {b0 : t(b0)^2 <= 1.96^2} solves a quadratic
# inequality: we compute it exactly instead of searching over a grid.
ar_set <- function(y, W, d, level = 0.95) {
  partial_out <- function(v) resid(lm(as.formula(paste(v, "~", W)), data = d))
  y_t <- partial_out(y); x_t <- partial_out("ln_export_area"); z_t <- partial_out("distsea")
  K   <- lm(as.formula(paste("distsea ~", W)), data = d)$rank + 1   # controls + instrument
  adj <- (nrow(d) - 1) / (nrow(d) - K)
  coef_and_var <- function(b0) {
    dd <- data.frame(u = y_t - b0 * x_t, z = z_t,
                     murdock_name = d$murdock_name, district = d$district)
    m <- lm(u ~ z - 1, data = dd)
    c(g = unname(coef(m)["z"]), V = adj * vcov_2way(m)[1, 1])
  }
  p_m1 <- coef_and_var(-1); p_0 <- coef_and_var(0); p_1 <- coef_and_var(1)
  g0 <- p_0[["g"]]; gx <- p_0[["g"]] - p_1[["g"]]          # g(b0) = g0 - gx * b0
  a  <- p_0[["V"]]                                           # V(b0) = a + b*b0 + c*b0^2
  b  <- (p_1[["V"]] - p_m1[["V"]]) / 2
  c2 <- (p_1[["V"]] + p_m1[["V"]]) / 2 - p_0[["V"]]
  k  <- qnorm(1 - (1 - level) / 2)^2
  A2 <- gx^2 - k * c2; A1 <- -2 * g0 * gx - k * b; A0 <- g0^2 - k * a
  disc <- A1^2 - 4 * A2 * A0
  if (A2 > 0 && disc >= 0) {
    roots <- sort((-A1 + c(-1, 1) * sqrt(disc)) / (2 * A2))
    c(lower = roots[1], upper = roots[2])
  } else {
    c(lower = -Inf, upper = Inf)   # unbounded set (very weak instrument)
  }
}

# ---- 3. Part A: Table 3 of the report -----------------------------------------
cat("\n===== PART A: IV with geographic controls (Table 3 of the report) =====\n")
rows <- list(); fs_stats <- list()
for (s in names(specs)) {
  W <- specs[[s]]
  for (y in outcomes) {
    f <- as.formula(paste(y, "~ ln_export_area +", W, "| distsea +", W))
    d <- sample_for(df, f)
    m <- ivreg(f, data = d)
    ar <- ar_set(y, W, d)
    rows[[length(rows) + 1]] <- data.frame(
      spec = s, outcome = y,
      coef = unname(coef(m)["ln_export_area"]),
      se   = se_of(vcov_2way_iv(m), "ln_export_area"),
      ar_lower = ar[["lower"]], ar_upper = ar[["upper"]],
      N = nobs(m))
    # First-stage F (SEs clustered by ethnic group) and partial R2 of the
    # instrument, reported for the trust-in-relatives sample
    if (y == "trust_relatives") {
      fs  <- lm(as.formula(paste("ln_export_area ~ distsea +", W)), data = d)
      fs0 <- lm(as.formula(paste("ln_export_area ~", W)), data = d)
      V_eth <- vcovCL(fs, cluster = ~ murdock_name, type = "HC1")
      fs_stats[[s]] <- data.frame(
        spec = s,
        first_stage_F = unname(coef(fs)["distsea"]^2 / V_eth["distsea", "distsea"]),
        # share of the remaining variation in slave exports explained by distsea
        partial_R2 = 1 - sum(resid(fs)^2) / sum(resid(fs0)^2))
    }
  }
  cat("  done:", s, "\n")
}
table3 <- do.call(rbind, rows)
fs_table <- do.call(rbind, fs_stats)

# Print in the layout of the report: coefficient, (SE), [AR set]
stars <- function(b, se) {
  p <- 2 * pnorm(-abs(b / se))
  ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.1, "*", "")))
}
for (s in names(specs)) {
  t <- table3[table3$spec == s, ]
  cat("\n", s, sprintf("   F = %.1f, partial R2 = %.1f%%", fs_table[fs_table$spec == s, "first_stage_F"],
                       100 * fs_table[fs_table$spec == s, "partial_R2"]), "\n")
  cat(sprintf("  %-20s %7.3f%-3s (%.3f)  [%.2f, %.2f]  N = %d\n", t$outcome, t$coef,
              stars(t$coef, t$se), t$se, t$ar_lower, t$ar_upper, t$N), sep = "")
}
write.csv(table3,   file.path(out_dir, "table3_extension_iv.csv"), row.names = FALSE)
write.csv(fs_table, file.path(out_dir, "table3_first_stage.csv"),  row.names = FALSE)

# ---- 4. Part B: baseline OLS with the quadratic geographic controls ------------
cat("\n===== PART B: OLS with quadratic geographic controls =====\n")
ols_quad <- do.call(rbind, lapply(outcomes, function(y) {
  est <- sapply(c(baseline_controls, paste(baseline_controls, "+", geo_quadratic)), function(W) {
    f <- as.formula(paste(y, "~ ln_export_area +", W))
    m <- lm(f, data = sample_for(df, f))
    c(coef(m)["ln_export_area"], se_of(vcov_2way(m), "ln_export_area"))
  })
  data.frame(outcome = y, coef_baseline = est[1, 1], coef_quadratic = est[1, 2],
             se_quadratic = est[2, 2],
             shrink_pct = 100 * (1 - est[1, 2] / est[1, 1]),
             p_quadratic = 2 * pnorm(-abs(est[1, 2] / est[2, 2])))
}))
print(ols_quad, digits = 3)
cat(sprintf("Absolute coefficients shrink by %.0f-%.0f%%; all significant at 5%%: %s\n",
            min(ols_quad$shrink_pct), max(ols_quad$shrink_pct), all(ols_quad$p_quadratic < 0.05)))
write.csv(ols_quad, file.path(out_dir, "ols_quadratic_geography.csv"), row.names = FALSE)

# ---- 5. Part C: leave one country out ------------------------------------------
# Re-estimate the baseline OLS (Table 2) and IV (Table 5) dropping one country at
# a time. In Zimbabwe only the trust-in-local-council question was asked, so for
# the other four outcomes dropping Zimbabwe changes nothing and is skipped:
# 16 + 4 x 16 + ... = 81 regressions per method instead of 85.
cat("\n===== PART C: leave one country out =====\n")
loo <- list()
for (y in outcomes) for (cty in sort(unique(df$isocode))) {
  sub <- df[df$isocode != cty, ]
  if (sum(!is.na(sub[[y]])) == sum(!is.na(df[[y]]))) next   # country not in this sample
  f_ols <- as.formula(paste(y, "~ ln_export_area +", baseline_controls))
  m_ols <- lm(f_ols, data = sample_for(sub, f_ols))
  f_iv  <- as.formula(paste(y, "~ ln_export_area +", W5, "| distsea +", W5))
  m_iv  <- ivreg(f_iv, data = sample_for(sub, f_iv))
  loo[[length(loo) + 1]] <- data.frame(
    outcome = y, dropped_country = cty,
    ols_coef = unname(coef(m_ols)["ln_export_area"]),
    ols_t    = unname(coef(m_ols)["ln_export_area"]) / se_of(vcov_2way(m_ols), "ln_export_area"),
    iv_coef  = unname(coef(m_iv)["ln_export_area"]),
    iv_t     = unname(coef(m_iv)["ln_export_area"]) / se_of(vcov_2way_iv(m_iv), "ln_export_area"))
}
loo <- do.call(rbind, loo)
cat("Regressions per method:", nrow(loo), "\n")
cat("OLS: negative", sum(loo$ols_coef < 0), "| significant at 5%:", sum(abs(loo$ols_t) > qnorm(0.975)), "\n")
cat("IV : negative", sum(loo$iv_coef < 0),  "| significant at 5%:", sum(abs(loo$iv_t) > qnorm(0.975)), "\n")
write.csv(loo, file.path(out_dir, "leave_one_country_out.csv"), row.names = FALSE)

cat("\nDone. Extension results saved in:", out_dir, "\n")
