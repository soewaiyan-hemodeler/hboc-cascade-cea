################################################################################
# 02_decision_model_functions.R
# Decision tree + cohort state-transition (Markov) model, DARTH style.
#
#   Decision tree : strategy -> index gene family -> relative is carrier or not
#                   -> tested or not -> risk-reducing surgery (RRM / RRSO / both / none)
#   Markov model  : one cohort trace per branch of the tree
#                   a_P = transition probability array [from, to, cycle]
#                   m_M = cohort trace                 [cycle, state]
#
# Cycle t = 0, 1, ..., 60 is age 40 + t (1-year cycles, lifetime to age 100).
# Discounting 3% from cycle 0. No within-cycle correction.
# Everything follows the thesis Excel model.
################################################################################

#--- States and strategies ------------------------------------------------------
v_names_states <- c("Well",
                    "BC1", "BC2", "BC3", "BC4", "BC5", "BC6",  # breast cancer, years 1-5 and 6+
                    "OC1", "OC2", "OC3", "OC4", "OC5", "OC6",  # ovarian cancer, years 1-5 and 6+
                    "Dead_SM", "Dead_BC", "Dead_OC")           # dead: other causes, BC, OC
n_states    <- length(v_names_states)
v_bc        <- paste0("BC", 1:6)
v_oc        <- paste0("OC", 1:6)
v_dead      <- c("Dead_SM", "Dead_BC", "Dead_OC")
v_alive     <- setdiff(v_names_states, v_dead)
v_m_init    <- setNames(c(1, rep(0, n_states - 1)), v_names_states)  # everyone starts Well
v_names_str <- c("No testing", "BRCA-only", "12-gene panel")

#' Apply a hazard ratio to an annual probability
hr_prob <- function(p, hr) 1 - (1 - p)^hr

################################################################################
# 1. DECISION TREE
################################################################################
#' List the branches of one strategy and the probability of each branch.
#'
#' Branch types:
#'   untested      not tested: gene risk (carrier) or population risk, routine screening
#'   negative      tested negative: population risk, no screening cost (as in Excel)
#'   surveillance  carrier, no surgery: enhanced surveillance
#'   rrm, rrso, both  carrier with risk-reducing surgery
build_decision_tree <- function(l_params_all, strategy) {
  with(l_params_all, {
    df_p <- calc_prevalence(l_params_all)
    v_tested_genes <- switch(strategy,
                             "No testing"    = character(0),
                             "BRCA-only"     = c("BRCA1", "BRCA2"),
                             "12-gene panel" = df_p$gene)
    l_rows <- list()
    for (g in df_p$gene) {
      w <- df_p$share_index[df_p$gene == g]          # share of index patients with gene g
      m <- df_mgmt[df_mgmt$gene == g, ]
      p_rrm  <- if (m$rrm_offered == 1)  p_uptake_rrm  else 0
      p_rrso <- if (m$rrso_offered == 1) p_uptake_rrso else 0
      age_rrso <- if (m$rrso_offered == 1) l_params_all[[paste0("n_age_rrso_", g)]] else NA
      surv <- m$surveillance_if_no_surgery

      if (g %in% v_tested_genes) {
        l_rows[[g]] <- data.frame(
          gene = c("population", g, g, g, g),
          type = c("negative", "both", "rrm", "rrso", "surveillance"),
          surv = c(NA, surv, surv, surv, surv),
          age_rrso = c(NA, age_rrso, age_rrso, age_rrso, age_rrso),
          prob = w * c(1 - p_inherit,
                       p_inherit * p_rrm * p_rrso,
                       p_inherit * p_rrm * (1 - p_rrso),
                       p_inherit * (1 - p_rrm) * p_rrso,
                       p_inherit * (1 - p_rrm) * (1 - p_rrso)))
      } else {
        l_rows[[g]] <- data.frame(
          gene = c("population", g), type = "untested", surv = NA, age_rrso = NA,
          prob = w * c(1 - p_inherit, p_inherit))
      }
    }
    df_tree <- do.call(rbind, l_rows)
    df_tree <- df_tree[df_tree$prob > 0, ]
    rownames(df_tree) <- NULL
    df_tree
  })
}

################################################################################
# 2. TRANSITION PROBABILITY ARRAY (one branch)
################################################################################
#' a_P[, , t] moves the cohort from cycle t to cycle t + 1. As in the Excel
#' model, it uses the probabilities for the age reached at cycle t + 1.
create_a_P <- function(branch, l_params_all, l_risk) {
  with(l_params_all, {
    n_cycles <- n_age_max - n_age_init
    v_age    <- n_age_init + 1:n_cycles               # age reached after each transition
    v_age_lu <- as.character(pmin(v_age, 99))

    # cancer risks, reduced by surgery from the surgery age onwards
    p_bc <- l_risk$breast[v_age_lu,  branch$gene]
    p_oc <- l_risk$ovarian[v_age_lu, branch$gene]
    after_rrm  <- v_age >= n_age_rrm
    after_rrso <- !is.na(branch$age_rrso) & v_age >= branch$age_rrso
    if (branch$type == "rrm") {
      p_bc <- ifelse(after_rrm, hr_prob(p_bc, hr_breast_rrm), p_bc)
      p_oc <- ifelse(after_rrm, hr_prob(p_oc, hr_ovarian_rrm), p_oc)
    }
    if (branch$type == "rrso") {
      p_bc <- ifelse(after_rrso, hr_prob(p_bc, hr_breast_rrso), p_bc)
      p_oc <- ifelse(after_rrso, hr_prob(p_oc, hr_ovarian_rrso), p_oc)
    }
    if (branch$type == "both") {
      p_bc <- ifelse(after_rrso, hr_prob(p_bc, hr_breast_both),
                     ifelse(after_rrm, hr_prob(p_bc, hr_breast_rrm), p_bc))
      p_oc <- ifelse(after_rrso, hr_prob(p_oc, hr_ovarian_both), p_oc)
    }

    p_die     <- calc_bg_mort(v_age, l_params_all)
    m_die_bc  <- calc_cancer_mort(v_age, "breast",  l_params_all)
    m_die_oc  <- calc_cancer_mort(v_age, "ovarian", l_params_all)

    a_P <- array(0, dim = c(n_states, n_states, n_cycles),
                 dimnames = list(v_names_states, v_names_states, 0:(n_cycles - 1)))
    # Well
    a_P["Well", "Well", ]    <- 1 - p_die - p_bc - p_oc
    a_P["Well", "BC1", ]     <- p_bc
    a_P["Well", "OC1", ]     <- p_oc
    a_P["Well", "Dead_SM", ] <- p_die
    # cancer years 1-5 (cancer mortality already includes other causes)
    for (k in 1:5) {
      a_P[v_bc[k], v_bc[k + 1], ] <- 1 - m_die_bc[, k]
      a_P[v_bc[k], "Dead_BC", ]   <- m_die_bc[, k]
      a_P[v_oc[k], v_oc[k + 1], ] <- 1 - m_die_oc[, k]
      a_P[v_oc[k], "Dead_OC", ]   <- m_die_oc[, k]
    }
    # after 5 years: background mortality only
    a_P["BC6", "BC6", ]     <- 1 - p_die - p_bc_recurrence
    a_P["BC6", "BC1", ]     <- p_bc_recurrence
    a_P["BC6", "Dead_SM", ] <- p_die
    a_P["OC6", "OC6", ]     <- 1 - p_die
    a_P["OC6", "Dead_SM", ] <- p_die
    # dead states are absorbing
    for (d in v_dead) a_P[d, d, ] <- 1
    a_P
  })
}

#' Checks (same as darthtools): probabilities in [0, 1] and rows sum to 1
check_transition_probability <- function(a_P, tol = 1e-12) {
  if (any(a_P < -tol | a_P > 1 + tol)) stop("Transition probabilities outside [0, 1]")
  invisible(TRUE)
}
check_sum_of_transition_array <- function(a_P, tol = 1e-12) {
  if (any(abs(apply(a_P, c(1, 3), sum) - 1) > tol)) stop("Rows of a_P do not sum to 1")
  invisible(TRUE)
}

################################################################################
# 3. COHORT TRACE (one branch)
################################################################################
run_cohort <- function(a_P) {
  n_cycles <- dim(a_P)[3]
  m_M <- matrix(0, n_cycles + 1, n_states, dimnames = list(0:n_cycles, v_names_states))
  m_M[1, ] <- v_m_init
  for (t in 1:n_cycles) {
    m_M[t + 1, ] <- m_M[t, ] %*% a_P[, , t]
  }
  m_M
}

################################################################################
# 4. COSTS, QALYs AND LIFE YEARS (one branch)
################################################################################
calc_branch_outcomes <- function(branch, m_M, l_params_all, perspective = "healthcare") {
  with(l_params_all, {
    n_cycles <- nrow(m_M) - 1
    v_age    <- n_age_init + 0:n_cycles
    v_well   <- m_M[, "Well"]
    has_rrm  <- branch$type %in% c("rrm", "both")
    has_rrso <- branch$type %in% c("rrso", "both")
    rrm_now  <- has_rrm  & v_age == n_age_rrm
    rrso_now <- has_rrso & !is.na(branch$age_rrso) & v_age == branch$age_rrso
    carrier_known <- branch$type %in% c("surveillance", "rrm", "rrso", "both")

    # discount weights (cycle 0 not discounted)
    v_dwc <- 1 / (1 + d_c)^(0:n_cycles)
    v_dwe <- 1 / (1 + d_e)^(0:n_cycles)

    #--- Utilities -------------------------------------------------------------
    v_u_pop <- calc_u_pop(v_age, l_params_all)
    m_u <- matrix(0, n_cycles + 1, n_states, dimnames = dimnames(m_M))
    m_u[, "Well"] <- v_u_pop -
      (carrier_known & v_age == n_age_init) * u_dec_knownpos -   # knowing you're a carrier, year 1
      rrm_now  * u_dec_rrm -                                     # year of RRM
      rrso_now * u_dec_rrso                                      # year of RRSO
    m_u[, v_bc] <- outer(v_u_pop, c(u_dec_bc_y1, u_dec_bc_y2, u_dec_bc_y3,
                                    u_dec_bc_y4, u_dec_bc_y5, u_dec_bc_y6), "-")
    m_u[, v_oc] <- outer(v_u_pop, c(u_dec_oc_y1, u_dec_oc_y2, u_dec_oc_y3,
                                    u_dec_oc_y4, u_dec_oc_y5, u_dec_oc_y6), "-")

    #--- Costs in the Well state ----------------------------------------------
    # surveillance continues after RRSO alone, stops after RRM
    on_surv <- branch$type %in% c("surveillance", "rrso") |
               (has_rrm & v_age < n_age_rrm)
    is_mri  <- branch$surv %in% c("mri_mammo", "mri_only")
    is_mg   <- branch$surv %in% c("mri_mammo", "annual_mammo")
    c_routine <- (branch$type == "untested") *
      (v_age >= n_age_mammo_routine_start & v_age <= n_age_mammo_routine_stop) * c_mammo / 2
    c_mri  <- on_surv * is_mri * (v_age >= n_age_mri_start & v_age <= n_age_mri_stop) * c_mri
    c_mg   <- on_surv * is_mg  * (v_age >= n_age_mammo_carrier_start &
                                  v_age <= n_age_mammo_carrier_stop) * c_mammo
    c_surg <- rrm_now * c_rrm + rrso_now * c_rrso
    c_hrt  <- has_rrso * (!is.na(branch$age_rrso) & v_age >= branch$age_rrso &
                          v_age <= n_age_hrt_stop) * c_hrt_annual
    c_prod <- if (perspective == "societal") rrm_now * c_prod_rrm + rrso_now * c_prod_rrso else 0

    #--- Cancer treatment costs by year since diagnosis ------------------------
    if (perspective == "healthcare") {
      m_c_bc <- matrix(c(c_bc_y1, c_bc_y2to5, c_bc_y2to5, c_bc_y2to5, c_bc_y2to5, 0),
                       n_cycles + 1, 6, byrow = TRUE)
      m_c_oc <- matrix(c(c_oc_y1, c_oc_y2, c_oc_y3, c_oc_y4, c_oc_y5, 0),
                       n_cycles + 1, 6, byrow = TRUE)
    } else {
      under65 <- v_age < 65
      c_y1    <- ifelse(under65, c_soc_bc_y1_u65,    c_soc_bc_y1_o65)
      c_y2to5 <- ifelse(under65, c_soc_bc_y2to5_u65, c_soc_bc_y2to5_o65)
      m_c_bc  <- cbind(c_y1, c_y2to5, c_y2to5, c_y2to5, c_y2to5, 0)
      m_c_oc  <- matrix(c(c_soc_oc_y1, c_soc_oc_y2, c_soc_oc_y3, c_soc_oc_y4, c_soc_oc_y5, 0),
                        n_cycles + 1, 6, byrow = TRUE)
    }

    #--- Palliative care: as in Excel, cost x people in the dead states --------
    v_c_pall <- as.numeric(m_M[, v_dead] %*% c(c_pall_sm, c_pall_bc, c_pall_oc))

    #--- Discounted totals -----------------------------------------------------
    disc_c <- function(v) sum(v * v_dwc)
    disc_e <- function(v) sum(v * v_dwe)
    c(routine       = disc_c(v_well * c_routine),
      mri           = disc_c(v_well * c_mri),
      mammo_carrier = disc_c(v_well * c_mg),
      surgery       = disc_c(v_well * c_surg),
      hrt           = disc_c(v_well * c_hrt),
      productivity  = disc_c(v_well * c_prod),
      bc_treat      = disc_c(rowSums(m_M[, v_bc] * m_c_bc)),
      oc_treat      = disc_c(rowSums(m_M[, v_oc] * m_c_oc)),
      palliative    = disc_c(v_c_pall),
      ly            = disc_e(rowSums(m_M[, v_alive])),
      qaly          = disc_e(rowSums(m_M * m_u)),
      bc_events     = sum(m_M[, "BC1"]),
      oc_events     = sum(m_M[, "OC1"]))
  })
}

################################################################################
# 5. DECISION MODEL: all strategies
################################################################################
#' @return df_ce: one row per strategy with costs by category, LYs and QALYs
decision_model <- function(l_params_all, perspective = "healthcare") {
  l_risk <- calc_annual_risk(l_params_all)
  c_test_per_person <- with(l_params_all, c_test + c_counselling + c_invitation)

  l_results <- lapply(v_names_str, function(strategy) {
    df_tree <- build_decision_tree(l_params_all, strategy)
    v_total <- 0
    for (i in seq_len(nrow(df_tree))) {
      branch <- df_tree[i, ]
      a_P <- create_a_P(branch, l_params_all, l_risk)
      check_transition_probability(a_P)
      check_sum_of_transition_array(a_P)
      m_M <- run_cohort(a_P)
      v_total <- v_total + branch$prob *
        calc_branch_outcomes(branch, m_M, l_params_all, perspective)
    }
    test <- sum(df_tree$prob[df_tree$type != "untested"]) *
      l_params_all$p_uptake_testing * c_test_per_person
    c(test = test, v_total)
  })

  df_ce <- data.frame(Strategy = v_names_str, do.call(rbind, l_results))
  v_cost_cols <- c("test", "routine", "mri", "mammo_carrier", "surgery", "hrt",
                   "productivity", "bc_treat", "oc_treat", "palliative")
  df_ce$Cost   <- rowSums(df_ce[, v_cost_cols])
  df_ce$Effect <- df_ce$qaly
  df_ce
}

################################################################################
# 6. LOOKING INSIDE THE MODEL (for checks)
################################################################################
#' Cohort traces of all branches of one strategy, each weighted by its
#' probability, and their sum (the trace of the whole strategy)
calc_strategy_trace <- function(l_params_all, strategy) {
  l_risk  <- calc_annual_risk(l_params_all)
  df_tree <- build_decision_tree(l_params_all, strategy)
  l_branch <- lapply(seq_len(nrow(df_tree)), function(i) {
    df_tree$prob[i] * run_cohort(create_a_P(df_tree[i, ], l_params_all, l_risk))
  })
  names(l_branch) <- paste(df_tree$gene, df_tree$type)
  list(df_tree = df_tree, l_branch = l_branch, m_M = Reduce(`+`, l_branch))
}

#' Key numbers of one strategy (per person; multiply by 10,000 for per 10,000)
calc_key_counts <- function(l_params_all, strategy) {
  l_tr <- calc_strategy_trace(l_params_all, strategy)
  df_tree <- l_tr$df_tree; m_M <- l_tr$m_M
  # surgeries = women still well at the surgery age (trace rows are cycles 0, 1, ...)
  row_of_age <- function(age) age - l_params_all$n_age_init + 1
  n_rrm <- 0; n_rrso <- 0
  for (i in which(df_tree$type %in% c("rrm", "both")))
    n_rrm  <- n_rrm  + l_tr$l_branch[[i]][row_of_age(l_params_all$n_age_rrm), "Well"]
  for (i in which(df_tree$type %in% c("rrso", "both")))
    n_rrso <- n_rrso + l_tr$l_branch[[i]][row_of_age(df_tree$age_rrso[i]), "Well"]
  data.frame(Strategy          = strategy,
             tested            = sum(df_tree$prob[df_tree$type != "untested"]),
             carriers_found    = sum(df_tree$prob[df_tree$type %in% c("both", "rrm", "rrso", "surveillance")]),
             rrm               = n_rrm,
             rrso              = n_rrso,
             breast_cancers    = sum(m_M[, "BC1"]),
             ovarian_cancers   = sum(m_M[, "OC1"]),
             breast_ca_deaths  = m_M[nrow(m_M), "Dead_BC"],
             ovarian_ca_deaths = m_M[nrow(m_M), "Dead_OC"])
}

################################################################################
# 7. ICERs
################################################################################
#' ICER of one strategy vs another (as reported in the thesis)
calc_pairwise_icer <- function(df_ce, str_new, str_comp) {
  d_cost   <- df_ce$Cost[df_ce$Strategy == str_new]   - df_ce$Cost[df_ce$Strategy == str_comp]
  d_effect <- df_ce$Effect[df_ce$Strategy == str_new] - df_ce$Effect[df_ce$Strategy == str_comp]
  if (d_cost <= 0 && d_effect >= 0) return("dominant")
  if (d_cost >= 0 && d_effect <= 0) return("dominated")
  d_cost / d_effect
}

#' Full incremental analysis with dampack (install.packages("dampack"))
calc_icers <- function(df_ce) {
  dampack::calculate_icers(cost = df_ce$Cost, effect = df_ce$Effect,
                           strategies = df_ce$Strategy)
}
