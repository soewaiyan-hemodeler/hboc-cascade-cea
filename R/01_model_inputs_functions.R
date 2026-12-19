################################################################################
# 01_model_inputs_functions.R
# Functions that load the model inputs and turn them into age-specific values.
#
# Model: cascade testing with a 12-gene panel vs BRCA-only vs no testing,
# female first-degree relatives, Sweden (MSc thesis, Karolinska Institutet).
# Reproduces the original Excel model of the thesis.
#
# DARTH naming: n_ number, p_ probability, hr_ hazard ratio, c_ cost,
# u_ utility, d_ discount rate, v_ vector, m_ matrix, a_ array,
# df_ data frame, l_ list.
################################################################################

#' Load all parameters and input tables into one list
load_all_params <- function(data_dir = "data") {
  df_params <- read.csv(file.path(data_dir, "parameters.csv"))
  l_params_all <- setNames(as.list(df_params$value), df_params$parameter)

  l_params_all$df_prev     <- read.csv(file.path(data_dir, "prevalence.csv"))
  l_params_all$df_cumrisk  <- read.csv(file.path(data_dir, "cumulative_risk.csv"))
  l_params_all$df_bg_inc   <- read.csv(file.path(data_dir, "background_incidence.csv"))
  l_params_all$df_rel_surv <- read.csv(file.path(data_dir, "relative_survival.csv"))
  l_params_all$df_u_pop    <- read.csv(file.path(data_dir, "utility_population.csv"))
  l_params_all$df_mgmt     <- read.csv(file.path(data_dir, "gene_management.csv"))
  l_params_all$df_life     <- read.csv(file.path(data_dir, "life_table.csv"))
  l_params_all
}

#' Change some parameters (used later in sensitivity analyses)
update_param_list <- function(l_params_all, params_updated) {
  l_params_all[names(params_updated)] <- params_updated
  l_params_all
}

#' Find the value of an age-banded table for each age
lookup_band <- function(v_age, df, col) {
  idx <- findInterval(v_age, df$age_from)
  idx[idx == 0] <- 1
  df[[col]][idx]
}

#' Share of each gene among index patients and prevalence among relatives
calc_prevalence <- function(l_params_all) {
  df <- l_params_all$df_prev
  df$share_index    <- df$index_prevalence / sum(df$index_prevalence)
  df$prev_relatives <- df$share_index * l_params_all$p_inherit
  df
}

#' Cumulative risk at reported ages -> annual probability for each age.
#' Constant hazard between reported ages, 0% at age 20, and the last
#' hazard carried forward after the last reported age.
cum_to_annual <- function(v_age_rep, v_cum_rep, v_age_out) {
  v_a  <- c(20, v_age_rep)
  v_F  <- c(0, v_cum_rep)
  v_h  <- -log((1 - v_F[-1]) / (1 - v_F[-length(v_F)])) / diff(v_a)
  v_h[!is.finite(v_h) | v_h < 0] <- 0
  seg  <- findInterval(v_age_out, v_a, rightmost.closed = TRUE)
  seg  <- pmin(pmax(seg, 1), length(v_h))
  1 - exp(-v_h[seg])
}

#' Annual breast and ovarian cancer probability by age (rows) and gene (columns).
#' Genes without raised risk for a cancer get the population risk.
calc_annual_risk <- function(l_params_all) {
  v_age   <- 20:l_params_all$n_age_max
  v_genes <- l_params_all$df_prev$gene
  df_mgmt <- l_params_all$df_mgmt
  df_cum  <- l_params_all$df_cumrisk
  l_risk  <- list()
  for (cancer in c("breast", "ovarian")) {
    v_pop  <- lookup_band(v_age, l_params_all$df_bg_inc, paste0(cancer, "_annual_risk"))
    m_risk <- matrix(v_pop, length(v_age), length(v_genes) + 1,
                     dimnames = list(v_age, c(v_genes, "population")))
    for (g in v_genes) {
      raised <- df_mgmt[df_mgmt$gene == g, paste0("elevated_", cancer, "_risk")] == 1
      d <- df_cum[df_cum$gene == g & df_cum$cancer == cancer, ]
      if (raised && nrow(d) > 0) {
        d <- d[order(d$age), ]
        m_risk[, g] <- cum_to_annual(d$age, d$cum_risk, v_age)
      }
    }
    l_risk[[cancer]] <- m_risk
  }
  l_risk
}

#' Background (other-cause) mortality by age.
#' As in the Excel model, the life-table value qx is converted with 1 - exp(-qx).
calc_bg_mort <- function(v_age, l_params_all) {
  df  <- l_params_all$df_life
  v_q <- df$qx[match(pmin(v_age, max(df$age)), df$age)]
  1 - exp(-v_q)
}

#' All-cause mortality in years 1-5 after a cancer diagnosis, by age.
#'   Year 1:    1 - (1 - q[age])         * RS1
#'   Year k>1:  1 - (1 - q[age + k - 1]) * (RS5 / RS1)^(1/4)
#' RS = relative survival for the age band. As in the Excel model:
#' year k uses background mortality at age + k - 1 (0 beyond age 100), and
#' year-1 RS at age 100 is 0.98 (breast) and 0 (ovarian).
#' @return matrix: rows = ages, columns = years 1-5 since diagnosis
calc_cancer_mort <- function(v_age, cancer, l_params_all) {
  df_rs <- l_params_all$df_rel_surv
  n_lt_max <- max(l_params_all$df_life$age)
  rs1 <- pmin(1, lookup_band(v_age, df_rs, paste0(cancer, "_rs_1y")) * l_params_all$rr_rel_surv)
  rs5 <- pmin(1, lookup_band(v_age, df_rs, paste0(cancer, "_rs_5y")) * l_params_all$rr_rel_surv)
  rs1_year1 <- ifelse(v_age >= 100, if (cancer == "breast") 0.98 else 0, rs1)

  m_mort <- matrix(NA, length(v_age), 5, dimnames = list(v_age, paste0("year", 1:5)))
  m_mort[, 1] <- 1 - (1 - calc_bg_mort(v_age, l_params_all)) * rs1_year1
  for (k in 2:5) {
    v_age_bg <- v_age + k - 1
    m_mort[, k] <- ifelse(v_age_bg > n_lt_max, 0,
                          1 - (1 - calc_bg_mort(v_age_bg, l_params_all)) * (rs5 / rs1)^(1 / 4))
  }
  m_mort
}

#' Utility of the general Swedish female population by age
calc_u_pop <- function(v_age, l_params_all) {
  lookup_band(v_age, l_params_all$df_u_pop, "utility")
}
