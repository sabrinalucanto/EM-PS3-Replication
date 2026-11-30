# =============================================================================
# PS3 - Replication of Nunn & Wantchekon (2011, AER)
# "The Slave Trade and the Origins of Mistrust in Africa"
#
# MASTER SCRIPT: runs the whole analysis, starting from the original data.
# How to run: open EM_PS3.Rproj in RStudio (this sets the working directory to
# this folder) and run this script, or from a terminal in this folder:
#   Rscript 00_master.R
# Total running time: about 6 minutes. All results are saved in output/.
# =============================================================================

# Packages used by the scripts (installed only if missing)
packages <- c("haven", "sandwich", "lmtest", "AER", "ggplot2")
missing  <- packages[!packages %in% rownames(installed.packages())]
if (length(missing) > 0) install.packages(missing)

dir.create("output", showWarnings = FALSE)

scripts <- c(
  "scripts/01_ols_tables1_2.R",   # Tables 1-2 of the paper  -> report Table 1, Figure 1
  "scripts/02_iv_tables5_6.R",    # Tables 5-6 of the paper  -> report Table 2
  "scripts/03_extension.R"        # our extension            -> report Table 3, Section 5
)
for (s in scripts) {
  cat("\n\n######## Running", s, "########\n")
  source(s, local = new.env(), echo = FALSE)   # each script runs in a clean environment
}

# Record the R and package versions used (for the README / Appendix A.1)
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
cat("\nAll done. Results are in output/; versions in output/sessionInfo.txt\n")
