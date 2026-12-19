################################################################################
# 01_base_case.R
# Base-case cost-effectiveness analysis.
################################################################################

source("R/01_model_inputs_functions.R")
source("R/02_decision_model_functions.R")

#### 1. Load parameters ########################################################
l_params_all <- load_all_params()

#### 2. Run the model ##########################################################
df_ce_hc  <- decision_model(l_params_all, perspective = "healthcare")
df_ce_soc <- decision_model(l_params_all, perspective = "societal")

#### 3. Costs, life years and QALYs per strategy ###############################
df_ce_hc[,  c("Strategy", "Cost", "ly", "Effect")]
df_ce_soc[, c("Strategy", "Cost", "ly", "Effect")]

#### 4. ICERs ##################################################################
fmt <- function(x) if (is.numeric(x)) format(round(x), big.mark = ",") else x
df_icer <- data.frame(
  comparison = c("BRCA-only vs no testing", "12-gene panel vs BRCA-only"),
  healthcare = c(fmt(calc_pairwise_icer(df_ce_hc,  "BRCA-only",     "No testing")),
                 fmt(calc_pairwise_icer(df_ce_hc,  "12-gene panel", "BRCA-only"))),
  societal   = c(fmt(calc_pairwise_icer(df_ce_soc, "BRCA-only",     "No testing")),
                 fmt(calc_pairwise_icer(df_ce_soc, "12-gene panel", "BRCA-only"))))
df_icer

# Full incremental analysis (requires the dampack package)
if (requireNamespace("dampack", quietly = TRUE)) calc_icers(df_ce_hc)

#### 5. Save results ###########################################################
dir.create("output", showWarnings = FALSE)
write.csv(df_ce_hc,  "output/base_case_healthcare.csv", row.names = FALSE)
write.csv(df_ce_soc, "output/base_case_societal.csv",   row.names = FALSE)
write.csv(df_icer,   "output/base_case_icers.csv",      row.names = FALSE)
