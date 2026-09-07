# Analyses specific to the omega = 0 design (Run B).
#
# The main design's regression cannot be reused here: nb.omega is held constant
# at 0, so every term involving it is inestimable. These mirror
# regression_analyses() with those terms dropped.


# Regression models for the omega = 0 design.
#   model0  intercept only, for the pseudo-R2 baseline
#   model1  contact selection only
#   model2  the main design's full specification minus omega and its
#           interactions -- this is the model reported in the manuscript
#   model3  as model2, but letting the contact selection effect vary with
#           infectivity, which is where the reversal actually lives
regression_analyses_no_omega <- function(ss_data) {

  model0_quasi <- glm(
    net.dynamic.pct.rec ~
      1,
    family = quasibinomial,
    data = ss_data
  )
  model1_quasi <- glm(
    net.dynamic.pct.rec ~
      nb.isselective,
    family = quasibinomial,
    data = ss_data
  )
  model2_quasi <- glm(
    net.dynamic.pct.rec ~
      nb.isselective +
      nb.N +
      nb.d +
      nb.alpha +
      nb.gamma +
      nb.sigma +
      nb.N*nb.d +
      nb.d*nb.gamma +
      nb.alpha*nb.gamma,
    family = quasibinomial,
    data = ss_data
  )
  model3_quasi <- glm(
    net.dynamic.pct.rec ~
      nb.isselective*nb.gamma +
      nb.N +
      nb.d +
      nb.alpha +
      nb.sigma +
      nb.N*nb.d +
      nb.d*nb.gamma +
      nb.alpha*nb.gamma,
    family = quasibinomial,
    data = ss_data
  )

  return(list(
    "models" = list(
      "model0" = model0_quasi,
      "model1" = model1_quasi,
      "model2" = model2_quasi,
      "model3" = model3_quasi
    ),
    "pseudo_r2" = list(
      "model1_r2" = round(pseudoR2(model0_quasi, model1_quasi), 3),
      "model2_r2" = round(pseudoR2(model0_quasi, model2_quasi), 3),
      "model3_r2" = round(pseudoR2(model0_quasi, model3_quasi), 3)
    )
  ))
}


# Control for the reversal reported in the omega = 0 design.
#
# The contact selection coefficient is negative in the main design and positive
# without baseline homophily. That could be an artefact of comparing a model
# that carries omega terms against one that cannot. Refitting the MAIN design
# with the same reduced specification removes that difference, so the two
# coefficients become comparable.
regression_main_reduced <- function(ss_data) {
  glm(
    net.dynamic.pct.rec ~
      nb.isselective +
      nb.N +
      nb.d +
      nb.alpha +
      nb.gamma +
      nb.sigma +
      nb.N*nb.d +
      nb.d*nb.gamma +
      nb.alpha*nb.gamma,
    family = quasibinomial,
    data = ss_data
  )
}


# End-of-outbreak homophily per simulation, for one condition.
# Pulled out because both designs need it and the expression is easy to get
# subtly wrong -- it is the LAST active-epidemic round of each run.
homophily_at_outbreak_end <- function(rs_data, selective) {
  rs_data %>%
    filter(nb.isselective == selective) %>%
    filter(sim.stage == "active-epidemic") %>%
    group_by(sim.cnt) %>%
    filter(sim.round == max(sim.round)) %>%
    ungroup() %>%
    pull(net.assortativity.risk.perception)
}
