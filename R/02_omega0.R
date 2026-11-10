# Analyses specific to the omega = 0 design (Run B).
#
# The main design's regression cannot be reused here: nb.omega is held constant
# at 0, so every term involving it is inestimable. These mirror
# regression_analyses() with those terms dropped.


# Regression models for the omega = 0 design.
#   model0  intercept only, for the pseudo-R2 baseline
#   model1  contact selection only
#   model2  the final specification, reported as Model 2 of Table 4. It includes
#           s x gamma, which is where the reversal lives: the disadvantage of
#           selective contact reduction grows with infectivity.
regression_analyses_no_omega <- function(ss_data) {

  # Model 2 is the final omega = 0 specification (W0_TERMS in
  # R/03_specification.R): the main design's structure without the terms
  # involving omega, alpha as a spline, and the s interactions the exemption
  # rule admits in this design, on the final data s x d, s x gamma and s x alpha
  # (record: target screen_s_w0).
  model0_quasi <- glm(net.dynamic.pct.rec ~ 1, family = quasibinomial, data = ss_data)
  model1_quasi <- fit_quasi("nb.isselective", ss_data)
  model2_quasi <- fit_quasi(W0_TERMS, ss_data)

  return(list(
    "models" = list(
      "model0" = model0_quasi,
      "model1" = model1_quasi,
      "model2" = model2_quasi
    ),
    "pseudo_r2" = list(
      "model1_r2" = round(pseudoR2(model0_quasi, model1_quasi), 3),
      "model2_r2" = round(pseudoR2(model0_quasi, model2_quasi), 3)
    ),
    "table_model1" = table_model("nb.isselective", ss_data),
    "table_model2" = table_model(W0_TERMS, ss_data)
  ))
}


# Control for the reversal reported in the omega = 0 design: the MAIN design
# fitted with exactly the omega = 0 specification, so that the coefficient of s
# can be compared without omega terms in one model and not the other. Centred,
# so the s coefficient is the effect at average infectivity in both.
regression_main_reduced <- function(ss_data) {
  table_model(W0_TERMS, ss_data)
}


# End-of-outbreak homophily per simulation, for one condition.
# Pulled out because both designs need it and the expression is easy to get
# subtly wrong -- it is the LAST active-epidemic round of each run.
# phase - for a BOTH design (after add_phase_time()): "static" or "dynamic",
#         the arm within which the last active-epidemic round is taken.
homophily_at_outbreak_end <- function(rs_data, selective, phase = NULL) {
  # select_phase() keeps the pre-epidemic rounds and the requested arm only, so
  # the active-epidemic rounds below all belong to that arm
  select_phase(rs_data, phase) %>%   # dynamic-only data: checked, unchanged
    filter(nb.isselective == selective) %>%
    filter(sim.stage == "active-epidemic") %>%
    group_by(sim.cnt) %>%
    filter(sim.round == max(sim.round)) %>%
    ungroup() %>%
    pull(net.assortativity.risk.perception)
}
