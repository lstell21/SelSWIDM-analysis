# Robustness batch, part 2 (task A18, 4 Nov 2026): the effects of s in arms A,
# B and C with the paper's main-design analyses, for the supplement.
#
# robustness_criteria.md, section 5: report only, after the final batches were
# submitted; no decision depends on it. The arms (R/11_robustness.R) have the
# main design's options (omega random, alpha ~ U[0, 0.9], 16 encounters) at N =
# 80, 240 and 480 with 20,000, 5,000 and 1,000 runs:
#   A  agent order and second-degree draw as 3e4e86d, burn-in zeta 10;
#   B  random agent order (D1), each second-degree neighbour once (D2), zeta 10;
#   C  as B with a burn-in of zeta = 30.
# B - A is what D1 and D2 change, C - B what the longer burn-in changes.
# Per arm, the analysis data are built as ss_data_filtered and rs_data_filtered
# are for the main design, pooled over the arm's three N, and the main-design
# targets' functions run on them unchanged: test_c1, test_c2, test_c3,
# gradient_main, twopart_main, test_takeoff_main, s_by_alpha,
# test_c3_main_reduced and ame_pp_main. Caveat: the arms weight N = 80 heavily
# (20,000 of 26,000 runs), the main design has equal runs per N, so the arm
# values compare with each other, not with the main design's numbers.

ROBUST2_ARM_LABELS <- c(A = "A: order and second-degree draw\nas 3e4e86d, burn-in 10",
                        B = "B: random order, each second-degree\nneighbour once, burn-in 10",
                        C = "C: as B, burn-in 30")
ROBUST2_COMPARISONS <- c("B - A", "C - B")
# omega bands as keys (w1 ... w6, as in AME_INVENTORY) and alpha bands (a1 ... a5)
ROBUST2_BAND_KEYS  <- setNames(paste0("w", seq_along(OMEGA_BAND_LABELS)), OMEGA_BAND_LABELS)
ROBUST2_ALPHA_KEYS <- setNames(paste0("a", seq_along(ALPHA_BAND_LABELS)), ALPHA_BAND_LABELS)
# the AME inventory items the main design produces (ame_main()), by key
ROBUST2_AME <- AME_INVENTORY[startsWith(AME_INVENTORY$id, "main |"), c("id", "key", "statement")]
ROBUST2_AME <- ROBUST2_AME[!duplicated(ROBUST2_AME$key), ]
# headline quantities: the macros and the first table of the report
ROBUST2_HEADLINE <- c("c1", "c2-mean", "to-all", "m1-main", "m2-main", "fs-pooled", paste0("fs-w", 1:6),
                      paste0("to-w", c(1, 2, 4, 5)), paste0("sg-w", c(1, 2, 4, 5)))


# data ----

# One arm as the main design's ss_data_filtered / rs_data_filtered are built
# (R/00_data-wrangling.R): read_and_merge_csvs() on each cell's split/ (N = 80,
# 240, 480 in that order), extend_data(), connected runs only (path length at
# onset < 100), the round summaries restricted to the connected runs' sim.cnt.
# Two differences, neither changing a value: nothing is written to a merge
# cache, and of the round summaries only what test_c1 reads is kept (the
# homophily at the last active-epidemic round of each connected run, as
# homophily_at_outbreak_end() takes it). Stops unless the round summaries' runs
# line up with the run summaries' (alpha and s of every run).
read_robust_arm <- function(arm, guard, root = ROBUST_ROOT) {
  if (is.null(guard)) return(NULL)
  splits <- paste0(root, arm, "-n", ROBUST_N, "/split")
  complete <- extend_data(do.call(rbind, lapply(splits, function(s) read_and_merge_csvs("simulation-summary.csv", s))), "ss")
  filtered <- complete %>% filter(net.pathlength.pre.epidemic.av < 100)
  rs <- extend_data(do.call(rbind, lapply(splits, function(s) read_and_merge_csvs("round-summary.csv", s))), "rs")
  first <- rs[rs$sim.round == 1, c("sim.cnt", "nb.alpha", "nb.isselective")]
  if (nrow(first) != nrow(complete) || any(abs(first$nb.alpha - complete$nb.alpha[first$sim.cnt]) > 1e-12) ||
      any(first$nb.isselective != complete$nb.isselective[first$sim.cnt])) {
    stop("robustness arm ", arm, ": the round summaries' runs do not line up with the run summaries'", call. = FALSE)
  }
  rs <- rs %>% filter(sim.cnt %in% unique(filtered$sim.cnt))
  end <- rs %>% filter(sim.stage == "active-epidemic") %>% group_by(sim.cnt) %>%
    filter(sim.round == max(sim.round)) %>% ungroup() %>%
    select(sim.cnt, nb.isselective, net.assortativity.risk.perception) %>% as.data.frame()
  list(arm = arm, complete = complete, filtered = filtered,
       c1 = list(selective = homophily_at_outbreak_end(rs, 1), random = homophily_at_outbreak_end(rs, 0)), end = end)
}


# the paper's analyses, per arm ----

# The main design's analyses on one arm, called as the targets call them (see
# test_c1 ... ame_pp_main in _targets.R). Added, each marked in the report:
# C1 within omega < 0.05 (a proxy for "networks that start unsorted", which
# the omega = 0 design tests in the paper), the mean difference in final size
# with Welch's interval (test_c2 is a Mann-Whitney test without an interval),
# and Newcombe's interval for the take-off difference of takeoff_test(). The
# fitted models are not kept: only what the report reads.
robust_arm_effects <- function(d) {
  if (is.null(d)) return(NULL)
  pct  <- d$filtered %>% mutate(net.dynamic.pct.rec = net.dynamic.pct.rec / 100)   # as test_c3's input
  prop <- d$filtered %>% as_proportion()
  test_c1 <- compare_groups(d$c1$selective, d$c1$random, is_correlation = TRUE)
  low <- d$end[d$end$sim.cnt %in% d$filtered$sim.cnt[d$filtered$nb.omega < OMEGA_BANDS[[1]][2]], ]
  test_c1_w1 <- compare_groups(low$net.assortativity.risk.perception[low$nb.isselective == 1],
                               low$net.assortativity.risk.perception[low$nb.isselective == 0], is_correlation = TRUE)
  size <- function(s) d$filtered %>% filter(nb.isselective == s) %>% pull(net.dynamic.pct.rec)
  test_c2 <- compare_groups(size(1), size(0))
  test_c3 <- regression_analyses(pct)
  gradient <- omega_gradient(prop)
  twopart <- omega_twopart(prop)
  takeoff <- takeoff_test(prop)
  s_by_alpha <- alpha_stratified_s(prop, d$complete)
  main_reduced <- regression_main_reduced(pct)
  ame <- ame_main(prop, test_c3, gradient, twopart, s_by_alpha, main_reduced)
  slim <- function(tm) c(tm[c("coefficients", "pseudo_r2", "n")], list(df = df.residual(tm$model)))
  list(arm = d$arm, runs = nrow(d$complete), connected = nrow(d$filtered),
       runs_by_N = table(d$complete$nb.N), connected_by_N = table(d$filtered$nb.N),
       test_c1 = c(test_c1, n = list(c(length(d$c1$selective), length(d$c1$random)))),
       test_c1_w1 = c(test_c1_w1, n = list(as.vector(table(factor(low$nb.isselective, c(1, 0)))))),
       test_c2 = test_c2, c2_welch = t.test(size(1), size(0)), c2_n = c(length(size(1)), length(size(0))),
       c3 = list(model1 = slim(test_c3$table_model1), model2 = slim(test_c3$table_model2),
                 blocks = test_c3$table_model2$blocks, pseudo_r2 = test_c3$pseudo_r2),
       gradient = gradient, twopart = twopart, takeoff = takeoff, s_by_alpha = s_by_alpha,
       main_reduced = slim(main_reduced), ame = ame)
}


# one table over the arms ----

r2_row <- function(key, family, label, unit, estimate, lo = NA_real_, hi = NA_real_, n = NA_real_, p = NA_real_) {
  data.frame(key = key, family = family, label = label, unit = unit, estimate = unname(estimate), lo = unname(lo),
             hi = unname(hi), n = unname(n), p = unname(p))
}

# log-odds coefficient with its interval: t on df, or normal (df = Inf)
r2_coef <- function(key, family, label, estimate, se, p = NA_real_, n = NA_real_, df = Inf) {
  q <- qt(0.975, df)
  r2_row(key, family, label, "log-odds", estimate, estimate - q * se, estimate + q * se, n, p)
}

c3_key <- function(term) paste0("c3-", gsub(":", "x", gsub("nb\\.", "", sub("nb.isselective", "s", term, fixed = TRUE))))

# Every quantity of one arm: key, family, label, unit, estimate, 95 % interval, n, p.
robust_arm_rows <- function(r) {
  z <- r$test_c1; zw <- r$test_c1_w1; c2 <- r$test_c2; tk <- r$takeoff
  ntk <- newcombe_diff_pp(tk$table["1", "1"], sum(tk$table["1", ]), tk$table["0", "1"], sum(tk$table["0", ]))
  c3 <- function(m, which) {
    co <- m$coefficients[m$coefficients$term != "(Intercept)", ]
    r2_coef(paste0(sub("^c3-", paste0("c3-", which, "-"), c3_key(co$term))), "C3 regression",
            paste0("Model ", sub("m", "", which), ": ", co$term, " (centred)"), co$estimate, co$se, co$p, m$n, m$df)
  }
  g <- r$gradient$bands; tp <- r$twopart; sa <- r$s_by_alpha
  mr <- r$main_reduced$coefficients["nb.isselective", ]
  am <- r$ame[match(ROBUST2_AME$id, r$ame$key), ]
  rbind(
    r2_row("c1", "C1 homophily", "homophily at the end of the outbreak, selective - random", "Fisher z",
           z$desc_group1_z$mean - z$desc_group2_z$mean, z$test$conf.int[1], z$test$conf.int[2], sum(z$n), z$`p-value`),
    r2_row("c1-raw", "C1 homophily", "homophily at the end of the outbreak, selective - random (raw assortativity, no interval)",
           "assortativity", z$desc_group1$mean - z$desc_group2$mean, n = sum(z$n)),
    r2_row("c1-w1", "C1 homophily", "as c1, omega < 0.05 only (proxy for networks that start unsorted; not in the paper)",
           "Fisher z", zw$desc_group1_z$mean - zw$desc_group2_z$mean, zw$test$conf.int[1], zw$test$conf.int[2], sum(zw$n), zw$`p-value`),
    r2_row("c2-median", "C2 final size", "median final size, selective - random (Mann-Whitney p; no interval)", "pp",
           c2$desc_group1$median - c2$desc_group2$median, n = sum(r$c2_n), p = c2$`p-value`),
    r2_row("c2-mean", "C2 final size", "mean final size, selective - random (Welch interval; added)", "pp",
           r$c2_welch$estimate[1] - r$c2_welch$estimate[2], r$c2_welch$conf.int[1], r$c2_welch$conf.int[2],
           sum(r$c2_n), r$c2_welch$p.value),
    r2_row("to-all", "Take-off", "take-off (> 10 % infected), selective - random (Newcombe interval; added)", "pp",
           tk$diff_pp, ntk[["lo"]], ntk[["hi"]], sum(tk$table), tk$p),
    c3(r$c3$model1, "m1"), c3(r$c3$model2, "m2"),
    r2_coef(paste0("grad-", ROBUST2_BAND_KEYS[g$band]), "Omega gradient", paste("s within omega", g$band), g$estimate, g$se, g$p, g$n),
    r2_row("grad-pooled", "Omega gradient", "s pooled over all runs (within-band specification; no interval returned)",
           "log-odds", r$gradient$pooled, n = sum(g$n)),
    r2_row("grad-weighted", "Omega gradient", "band estimates weighted by their share of runs (no interval returned)",
           "log-odds", r$gradient$weighted_sum, n = sum(g$n)),
    r2_coef(paste0("tp-take-", ROBUST2_BAND_KEYS[tp$band]), "Two-part", paste("take-off, s within omega", tp$band),
            tp$b_take, tp$se_take, tp$p_take, tp$n),
    r2_coef(paste0("tp-cond-", ROBUST2_BAND_KEYS[tp$band]), "Two-part", paste("size given take-off, s within omega", tp$band),
            tp$b_cond, tp$se_cond, tp$p_cond, tp$n_takeoff),
    r2_coef(paste0("alpha-", ROBUST2_ALPHA_KEYS[sa$band]), "s by alpha", paste("s within alpha", sa$band), sa$estimate,
            sa$se, sa$p, sa$n),
    r2_coef("w0spec-s", "omega = 0 specification", "s, main design under the omega = 0 specification (centred)",
            mr$estimate, mr$se, mr$p, r$main_reduced$n, r$main_reduced$df),
    r2_row(ROBUST2_AME$key, "AME (pp)", ROBUST2_AME$statement, "pp", am$ame_pp, am$lo, am$hi, am$n))
}

# All arms in one long table: the arms' rows, then B - A and C - B. Between
# arms (independent samples): difference of the estimates, 95 % interval
# +- 1.96 x sqrt(se_1^2 + se_2^2) with each arm's se = half the width of its
# 95 % interval / 1.96 (exact for the t and Wald intervals; for the
# percentile intervals of the AMEs and Newcombe's an approximation).
r2_between <- function(rows, x, y) {
  z <- qnorm(0.975)
  a <- rows[rows$arm == x, ]; b <- rows[rows$arm == y, ][match(a$key, rows$key[rows$arm == y]), ]
  est <- a$estimate - b$estimate
  se <- sqrt(((a$hi - a$lo) / (2 * z))^2 + ((b$hi - b$lo) / (2 * z))^2)
  data.frame(arm = paste(x, "-", y), a[, c("key", "family", "label", "unit")], estimate = est, lo = est - z * se,
             hi = est + z * se, n = NA_real_, p = NA_real_)
}

robust2_table <- function(effects) {
  if (is.null(effects) || any(vapply(effects, is.null, logical(1)))) return(NULL)
  rows <- do.call(rbind, lapply(names(effects), function(a) cbind(arm = a, robust_arm_rows(effects[[a]]))))
  tab <- rbind(rows, r2_between(rows, "B", "A"), r2_between(rows, "C", "B"))
  rownames(tab) <- NULL
  meta <- do.call(rbind, lapply(effects, function(r) data.frame(
    arm = r$arm, N = c(as.numeric(names(r$runs_by_N)), NA), runs = c(as.vector(r$runs_by_N), r$runs),
    connected = c(as.vector(r$connected_by_N), r$connected))))
  list(table = tab, meta = meta, statements = robust2_statements(tab))
}

# value of one key in one arm or comparison
r2_get <- function(tab, key, arm) tab[tab$key == key & tab$arm == arm, ]

# sign of a quantity as its interval decides it: "+" (above 0), "-" (below), "0" (includes 0)
r2_sign <- function(tab, key, arm) {
  x <- r2_get(tab, key, arm)
  if (nrow(x) != 1 || is.na(x$lo)) return(NA_character_)
  if (x$lo > 0) "+" else if (x$hi < 0) "-" else "0"
}


# the paper's statements ----

# The main-design statements tagged % RERUN in PRE_abstract.tex,
# 10_Introduction.tex and 80_conclusion.tex (manuscript 2f4da1a), merged where
# the files say the same, with the quantities that decide them here. Rules
# (signs from the 95 % intervals, "+" above 0, "-" below):
#   homophily:  c1 is "+";
#   sign:       in the low omega bands (w1 < 0.05, w2 0.05-0.15) at least one
#               AME on final size "+" and none "-", in the high ones (w4 ... w6,
#               omega >= 0.35) at least one "-" and none "+";
#   takeoff:    take-off AME in w1, w2: at least one "+", none "-";
#   contained:  size-given-take-off AME in w4, w5: at least one "-", none "+";
#   protects:   no final-size AME "-" in w1, w2 and at least one "-" in w4 ... w6.
ROBUST2_STATEMENTS <- tibble::tribble(
  ~id, ~statement, ~where, ~rule,
  "S1", "Selective contact reduction generates (strong) health behavior homophily",
  "PRE_abstract.tex:6; 10_Introduction.tex:19; 80_conclusion.tex:6", "homophily",
  "S2", "... also in networks that start unsorted", "PRE_abstract.tex:6; 10_Introduction.tex:19; 80_conclusion.tex:6",
  "unsorted",
  "S3", "Its effect on outbreak size depends on how sorted the network already is: larger outbreaks in unsorted networks, smaller ones in sorted networks",
  "PRE_abstract.tex:7-8; 10_Introduction.tex:20", "sign",
  "S4", "In unsorted networks, because (more) outbreaks take off", "PRE_abstract.tex:8; 10_Introduction.tex:20; 80_conclusion.tex:7",
  "takeoff",
  "S5", "In sorted networks smaller outbreaks, because outbreaks under way are contained", "PRE_abstract.tex:8", "contained",
  "S6", "Emergent homophily protects only where some pre-existing sorting exists (flocking under threat helps where the flock already exists)",
  "PRE_abstract.tex:9; 10_Introduction.tex:21; 80_conclusion.tex:7-8", "protects",
  "S7", "Outbreaks of weakly infectious diseases peak at moderate clustering, but only when agents adapt their contacts (exploratory)",
  "PRE_abstract.tex:10", "paired",
  "S8", "The origin and timing of homophily, not only its level, condition its consequences (the study's contribution)",
  "PRE_abstract.tex:11; 10_Introduction.tex:22; 80_conclusion.tex:9", "interpretation",
  "S9", "Three designs; the third runs each outbreak on a frozen and on an adapting copy of the same network",
  "10_Introduction.tex:17", "design")
ROBUST2_RULE_KEYS <- list(homophily = "c1", unsorted = "c1-w1", sign = paste0("fs-w", c(1, 2, 4, 5, 6)),
                          takeoff = paste0("to-w", 1:2), contained = paste0("sg-w", 4:5),
                          protects = paste0("fs-w", c(1, 2, 4, 5, 6)), paired = character(0),
                          interpretation = character(0), design = character(0))
ROBUST2_NOT_TESTABLE <- c(unsorted = "not testable here (needs the omega = 0 design; c1-w1 is a proxy)",
                          paired = "not testable here (needs the frozen arm of the paired design)",
                          interpretation = "not testable here (an interpretation; rests on S3 and S6 and the omega = 0 design)",
                          design = "not testable here (describes the designs)")

robust2_verdict <- function(tab, rule, arm) {
  s <- function(keys) vapply(keys, function(k) r2_sign(tab, k, arm), character(1))
  low <- c("w1", "w2"); high <- c("w4", "w5", "w6")
  ok <- switch(rule,
    homophily = s("c1") == "+",
    sign = { l <- s(paste0("fs-", low)); h <- s(paste0("fs-", high))
             any(l == "+") && !any(l == "-") && any(h == "-") && !any(h == "+") },
    takeoff = { x <- s(paste0("to-", low)); any(x == "+") && !any(x == "-") },
    contained = { x <- s(paste0("sg-", c("w4", "w5"))); any(x == "-") && !any(x == "+") },
    protects = !any(s(paste0("fs-", low)) == "-") && any(s(paste0("fs-", high)) == "-"),
    NA)
  if (is.na(ok)) ROBUST2_NOT_TESTABLE[[rule]] else if (ok) "holds" else "does not hold"
}

robust2_statements <- function(tab) {
  out <- ROBUST2_STATEMENTS
  for (a in ROBUST_ARMS) out[[a]] <- vapply(out$rule, function(r) robust2_verdict(tab, r, a), character(1))
  out$keys <- vapply(out$rule, function(r) paste(ROBUST2_RULE_KEYS[[r]], collapse = ", "), character(1))
  as.data.frame(out)
}


# outputs ----

r2_fmt <- function(x, unit) {
  s <- ifelse(unit == "pp", formatC(x, format = "f", digits = 1), formatC(x, format = "f", digits = 3))
  ifelse(is.na(x), "", trimws(s))
}
r2_cell <- function(x) {
  ifelse(is.na(x$estimate), "", paste0(r2_fmt(x$estimate, x$unit),
                                       ifelse(is.na(x$lo), "", paste0(" [", r2_fmt(x$lo, x$unit), ", ", r2_fmt(x$hi, x$unit), "]"))))
}

write_robust2_csv <- function(rp, path = "reports/robustness_part2.csv") {
  if (is.null(rp)) return(NULL)
  st <- rp$statements
  out <- rbind(
    cbind(rp$table, result = ""),
    data.frame(arm = rp$meta$arm, key = ifelse(is.na(rp$meta$N), "runs", paste0("runs-n", rp$meta$N)), family = "data",
               label = "runs (n) and connected runs (estimate)", unit = "runs", estimate = rp$meta$connected, lo = NA,
               hi = NA, n = rp$meta$runs, p = NA, result = ""),
    do.call(rbind, lapply(ROBUST_ARMS, function(a) data.frame(
      arm = a, key = st$id, family = "statement", label = paste0(st$statement, " [", st$where, "]"), unit = "",
      estimate = NA, lo = NA, hi = NA, n = NA, p = NA, result = paste0(st[[a]], " (", st$keys, ")")))))
  write.csv(out, path, row.names = FALSE, na = "")
  path
}

write_robust2_md <- function(rp, path = "reports/robustness_part2.md") {
  if (is.null(rp)) return(NULL)
  tab <- rp$table; st <- rp$statements; m <- rp$meta
  cols <- c(ROBUST_ARMS, ROBUST2_COMPARISONS)
  wide <- function(keys) vapply(keys, function(k) {
    x <- tab[tab$key == k, ][match(cols, tab$arm[tab$key == k]), ]
    sprintf("| %s | %s | %s | %s |", k, x$label[1], x$unit[1], paste(r2_cell(x), collapse = " | "))
  }, character(1))
  head <- c(paste0("| key | quantity | unit | ", paste(cols, collapse = " | "), " |"), paste0("|", strrep("---|", 3 + length(cols))))
  fam <- function(f) c(paste("###", f), "", head, wide(unique(tab$key[tab$family == f & tab$arm == "A"])), "")
  fp <- function(p) ifelse(is.na(p), "", ifelse(p < 1e-16, "< 1e-16", ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                                                                                formatC(p, format = "f", digits = 3))))
  pk <- function(k) vapply(ROBUST_ARMS, function(a) fp(r2_get(tab, k, a)$p), character(1))
  lines <- c(
    "# Robustness batch, part 2: effects of s by arm",
    "",
    paste("Generated by target robustness2_md of SelSWIDM-analysis (R/12_robustness_part2.R). Do not edit: rerun the pipeline.",
          "Written", format(Sys.Date()), "from data/robustness/ (robust.tgz, unpacked and guarded in A17).",
          "robustness_criteria.md, section 5: report only, for the supplement; no decision depends on it."),
    "",
    paste("Arms (main design's options: omega random, alpha ~ U[0, 0.9], 16 encounters; N = 80, 240, 480):",
          "A: agent order and second-degree draw as 3e4e86d, burn-in 10; B: random agent order (D1), each second-degree",
          "neighbour once (D2), burn-in 10; C: as B with a burn-in of 30. B - A: what D1 and D2 change; C - B: what the",
          "longer burn-in changes."),
    "",
    paste("**Caveat.** The arms weight N = 80 heavily (20,000 of 26,000 runs per arm), the main design has equal runs per N:",
          "the arm values compare with each other, not with the main design's numbers in the paper."),
    "",
    paste("Per arm, the analysis data are built as ss_data_filtered and rs_data_filtered are for the main design (same",
          "reader, extend_data(), exclusion of disconnected networks, as_proportion()), pooled over the arm's three N, and",
          "the main design's functions run unchanged: test_c1, test_c2, test_c3, gradient_main (omega_gradient), twopart_main",
          "(omega_twopart), test_takeoff_main (takeoff_test), s_by_alpha, test_c3_main_reduced and ame_pp_main (ame_main).",
          "95 % intervals per arm as the paper's (t for coefficients and C1, simulation percentile for the AMEs); between",
          "arms (independent samples) the difference with +- 1.96 x sqrt(se_1^2 + se_2^2), each se from its arm's interval",
          "(half-width / 1.96). No Holm."),
    "",
    "| arm | runs N = 80 / 240 / 480 | connected N = 80 / 240 / 480 | runs | connected |", "|---|---|---|---|---|",
    vapply(ROBUST_ARMS, function(a) {
      x <- m[m$arm == a, ]
      sprintf("| %s | %s | %s | %d | %d |", a, paste(x$runs[!is.na(x$N)], collapse = " / "),
              paste(x$connected[!is.na(x$N)], collapse = " / "), x$runs[is.na(x$N)], x$connected[is.na(x$N)])
    }, character(1)),
    "",
    "## The paper's statements",
    "",
    paste("Main-design statements tagged % RERUN in PRE_abstract.tex, 10_Introduction.tex and 80_conclusion.tex",
          "(manuscript 2f4da1a), merged where the files say the same. Signs from the 95 % intervals. Rules: S1 c1 above 0;",
          "S3 final-size AME in the low omega bands (w1 < 0.05, w2 0.05-0.15) at least once above 0 and never below,",
          "in the high bands (w4 0.35-0.65, w5 0.65-0.85, w6 >= 0.85) at least once below 0 and never above; S4 take-off",
          "AME in w1, w2 at least once above 0, never below; S5 size-given-take-off AME in w4, w5 at least once below 0,",
          "never above; S6 no final-size AME below 0 in w1, w2 and at least one below 0 in w4 to w6."),
    "",
    "| | paper statement | where | A | B | C | deciding quantities |", "|---|---|---|---|---|---|---|",
    sprintf("| %s | %s | %s | %s | %s | %s | %s |", st$id, st$statement, st$where, st$A, st$B, st$C, st$keys),
    "",
    "Deciding numbers (AMEs in pp with 95 % intervals; c1 in Fisher z):",
    "",
    head,
    wide(unique(unlist(ROBUST2_RULE_KEYS))),
    "",
    "## Headline quantities",
    "",
    head,
    wide(ROBUST2_HEADLINE),
    "",
    sprintf("p per arm (A / B / C): C1 %s; C2 Mann-Whitney %s; take-off chi-square %s.",
            paste(pk("c1"), collapse = " / "), paste(pk("c2-median"), collapse = " / "), paste(pk("to-all"), collapse = " / ")),
    "",
    "## Every quantity",
    "",
    unlist(lapply(unique(tab$family), fam)),
    "## Computed differently from the paper, or not at all",
    "",
    "- Data: no merge cache is written, and of the round summaries only what test_c1 reads is kept (the homophily at the last active-epidemic round of each connected run); the values are the ones the main design's readers give. The reader checks that the round summaries' runs line up with the run summaries' (alpha and s of every run).",
    "- N grid: three levels (80, 240, 480) instead of six. N enters every model linearly, so the specifications run unchanged; the AMEs at N = 80 and N = 480 (m2-main-n80, m2-main-n480) are inside the arms' range. Figures binned by N (c3_me_01) are not reproduced.",
    "- alpha: U[0, 0.9], so the top alpha band of s_by_alpha (alpha-a5, fs-a5; labelled 0.8-0.9 since A19) holds alpha 0.8-0.9 only.",
    "- C2: test_c2 is a Mann-Whitney test (the data are not normal), which gives no interval: the median difference is reported with its p, and the mean difference with Welch's interval is added (c2-mean).",
    "- Take-off: takeoff_test() gives the difference and the chi-square test; Newcombe's interval for the difference is added (to-all).",
    "- C1 within omega < 0.05 (c1-w1) is not a paper analysis: a proxy for S2, which the paper tests on the omega = 0 design.",
    "- omega_gradient() returns the pooled and the weighted estimates without a standard error (grad-pooled, grad-weighted, log-odds); their pp versions fs-pooled and fs-bandavg carry intervals.",
    "- Between-arm intervals are normal approximations from the arms' intervals (see above).",
    "- Figure: plots/print/appendix/robust_omega_gradient_pp.png, the AME of s on final size by omega band (fs-w1 to fs-w6) for the three arms in one panel.")
  writeLines(lines, path, useBytes = TRUE)
  path
}

# reports/robustness_macros.tex, for a supplement paragraph: \robust{key} with
# key <quantity>-<arm> (A, B, C) or <quantity>-ba / -cb (B - A, C - B), each
# also as -ci (the interval), for the headline quantities.
write_robust2_macros <- function(rp, path = "reports/robustness_macros.tex") {
  if (is.null(rp)) return(NULL)
  tab <- rp$table[rp$table$key %in% ROBUST2_HEADLINE, ]
  tab <- tab[order(match(tab$key, ROBUST2_HEADLINE), match(tab$arm, c(ROBUST_ARMS, ROBUST2_COMPARISONS))), ]
  suffix <- c(A = "A", B = "B", C = "C", "B - A" = "ba", "C - B" = "cb")[tab$arm]
  num <- function(x, unit, sign = FALSE) {
    s <- ifelse(unit == "pp", fmt_pp(x, sign), sprintf("%.3f", x))
    if (!sign) return(s)
    ifelse(unit == "pp", s, ifelse(startsWith(s, "-") | s == "0.000", s, paste0("+", s)))
  }
  m <- function(x) paste0("$", x, "$")
  vals <- c(setNames(m(num(tab$estimate, tab$unit, sign = TRUE)), paste0(tab$key, "-", suffix)),
            setNames(ifelse(is.na(tab$lo), "", sprintf("[%s, %s]", m(num(tab$lo, tab$unit)), m(num(tab$hi, tab$unit)))),
                     paste0(tab$key, "-", suffix, "-ci")))
  vals <- vals[order(match(sub("-ci$", "", names(vals)), paste0(tab$key, "-", suffix)), grepl("-ci$", names(vals)))]
  lines <- c(
    "% Generated by target robustness_macros of SelSWIDM-analysis (R/12_robustness_part2.R). Do not edit: rerun the pipeline.",
    paste0("% Written ", format(Sys.Date()), ". Robustness batch, part 2: effects of s in arms A, B, C (see reports/robustness_part2.md)."),
    "% Keys <quantity>-<arm>: the value in arm A, B or C; <quantity>-ba and <quantity>-cb: the differences B - A",
    "% (agent order and second-degree draw) and C - B (burn-in 30 instead of 10); each also as <key>-ci, the 95 % interval.",
    "% Quantities: c1 (homophily at the end of the outbreak, selective - random, Fisher z, three decimals); in pp with one",
    "% decimal: c2-mean (mean final size), to-all (take-off), and the AMEs of reports/ame_pp.csv's keys m1-main, m2-main,",
    "% fs-pooled, fs-w1 ... fs-w6, to-w1, to-w2, to-w4, to-w5, sg-w1, sg-w2, sg-w4, sg-w5. Signed values, in math mode.",
    "% \\robust{key}: the value. An unknown key prints ??key?? and warns.",
    paste0("\\providecommand{\\robust}[1]{\\ifcsname robust@#1\\endcsname\\csname robust@#1\\endcsname",
           "\\else\\textbf{??#1??}\\PackageWarning{robustness_macros}{Unknown robustness key `#1'}\\fi}"),
    "",
    sprintf("\\expandafter\\def\\csname robust@%s\\endcsname{%s}", names(vals), vals))
  writeLines(lines, path, useBytes = TRUE)
  path
}

# Figure for the supplement: the AME of s on final size by omega band (pp, 95 %
# simulation intervals) for the three arms in one panel, in the look of the pp
# figures (plot_omega_gradient_pp()).
plot_robust2_gradient <- function(rp) {
  if (is.null(rp)) return(NULL)
  d <- rp$table[rp$table$key %in% paste0("fs-", ROBUST2_BAND_KEYS) & rp$table$arm %in% ROBUST_ARMS, ]
  d$band <- factor(OMEGA_BAND_DISPLAY[match(sub("fs-", "", d$key), ROBUST2_BAND_KEYS)], levels = OMEGA_BAND_DISPLAY)
  d$arm  <- factor(ROBUST2_ARM_LABELS[d$arm], levels = ROBUST2_ARM_LABELS)
  dodge <- position_dodge(width = 0.5)
  ggplot(d, aes(band, estimate, colour = arm)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = FIG_BAR_LINEWIDTH, position = dodge) +
    geom_point(size = FIG_ESTIMATE_SIZE, position = dodge) +
    scale_colour_manual(values = setNames(PAL_SHARE, ROBUST2_ARM_LABELS)) +
    labs(x = FIG_LABELS$omega_baseline, y = FIG_LABELS$effect_pp, colour = "Robustness arm") +
    theme_selcor() +
    theme(legend.key.height = unit(2.2, "lines"), axis.text.x = element_text(angle = 45, hjust = 1))
}
