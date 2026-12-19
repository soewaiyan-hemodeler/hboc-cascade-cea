################################################################################
# 02_model_checks.R
# Checks of the model: cohort traces, key numbers, and comparison with the
# original Excel model used in the thesis.
################################################################################

source("R/01_model_inputs_functions.R")
source("R/02_decision_model_functions.R")
l_params_all <- load_all_params()

#### 1. Decision tree: who enters the Markov model, in which branch ############
df_tree <- build_decision_tree(l_params_all, "12-gene panel")
df_tree
sum(df_tree$prob)                                    # whole cohort = 1

#### 2. Cohort trace of a strategy #############################################
l_trace <- calc_strategy_trace(l_params_all, "12-gene panel")
round(l_trace$m_M[c(1, 11, 21, 31, 41, 51, 61), ], 4)  # ages 40, 50, ..., 100
range(rowSums(l_trace$m_M))                          # every cycle sums to 1

# Trace of one branch, e.g. BRCA1 carriers with RRM + RRSO
round(l_trace$l_branch[["BRCA1 both"]][1:6, ], 6)

#### 3. Key numbers per 10,000 relatives #######################################
df_counts <- do.call(rbind, lapply(v_names_str, calc_key_counts, l_params_all = l_params_all))
df_counts[, -1] <- round(df_counts[, -1] * 10000)
df_counts

#### 4. Comparison with the Excel model (thesis) ###############################
df_hc  <- decision_model(l_params_all, "healthcare")
df_soc <- decision_model(l_params_all, "societal")
df_hc$total_cost          <- df_hc$Cost
df_hc$total_cost_societal <- df_soc$Cost
df_excel <- read.csv("data/thesis_targets.csv")
df_excel$Strategy <- c(panel12 = "12-gene panel", brca_only = "BRCA-only",
                       none = "No testing")[df_excel$strategy]
df_excel$r_model    <- mapply(function(s, o) df_hc[df_hc$Strategy == s, o],
                              df_excel$Strategy, df_excel$outcome)
df_excel$difference <- df_excel$r_model - df_excel$value
df_excel[, c("Strategy", "outcome", "value", "r_model", "difference")]
max(abs(df_excel$difference))                        # ~0: R reproduces Excel

write.csv(df_counts, "output/key_numbers_per_10000.csv", row.names = FALSE)
write.csv(df_excel,  "output/comparison_with_excel.csv", row.names = FALSE)
