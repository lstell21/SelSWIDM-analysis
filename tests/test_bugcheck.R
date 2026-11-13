# Bug check (R/07_bugcheck.R).   Rscript tests/test_bugcheck.R
#   1. HC1 standard errors against closed forms (sandwich is not in renv.lock).
#   2. Parameter list from a config.properties.source.
#   3. The whole chain on a synthetic two-build batch with known effects.
#   4. The pipeline targets, once the real batches are built.
source("tests/setup.R")


cat("\n## HC1 against closed forms\n")
set.seed(3)
y <- rnorm(50, 10, 3)
h <- ols_hc1(y ~ 1, data.frame(y = y))
check("intercept only: HC1 SE = sd / sqrt(n)", isTRUE(all.equal(unname(h$se), sd(y) / sqrt(50))))
s <- rep(0:1, c(30, 20)); y2 <- rnorm(50, 5 + 2 * s, 1 + s)
h2 <- ols_hc1(y ~ s, data.frame(y = y2, s = s))
v <- function(x) mean((x - mean(x))^2)   # biased variance
hc0 <- sqrt(v(y2[s == 1]) / 20 + v(y2[s == 0]) / 30)
check("binary regressor: HC1 SE of the slope = sqrt(n / (n - 2)) x HC0 (biased group variances)",
      isTRUE(all.equal(unname(h2$se["s"]), hc0 * sqrt(50 / 48))))
X <- cbind(1, s, rnorm(50)); y3 <- drop(X %*% c(1, 2, 3)) + rnorm(50) * (1 + abs(X[, 3]))
h3 <- ols_hc1(y ~ s + x, data.frame(y = y3, s = s, x = X[, 3]))
e <- residuals(lm(y3 ~ X - 1)); B <- solve(crossprod(X))
meat <- Reduce(`+`, lapply(seq_len(50), function(i) e[i]^2 * tcrossprod(X[i, ])))
check("three regressors: HC1 matches the sandwich summed observation by observation",
      isTRUE(all.equal(unname(h3$vcov), unname(B %*% meat %*% B * 50 / 47))))


cat("\n## parameters drawn at random\n")
cfg <- c("nb.alpha.random=true", "nb.alpha=0.15,0.85", "nb.d.random=true", "nb.gamma.random=true ",
         "nb.N.random=false", "nb.selective.random=true", "nb.r.sigma.random=true", "cidm.N.random=true",
         "# nb.sigma.random=true")
check("nb.*.random=true keys without s, other models and comments",
      identical(bugcheck_random_parameters(cfg), c("nb.alpha", "nb.d", "nb.gamma", "nb.r.sigma")))


cat("\n## synthetic two-build batch\n")
root <- file.path(tempdir(), "bugcheck-test"); unlink(root, recursive = TRUE)
make_build <- function(build, effect, seed) {
  set.seed(seed)
  for (sh in c("n80-s1", "n80-s2")) {
    d <- file.path(root, build, "split", sh); dir.create(file.path(d, "data", "nunnerbuskens"), recursive = TRUE)
    writeLines(c("nb.N=80", "nb.omega=0"), file.path(d, "config.properties"))
    n <- 2000; sel <- rbinom(n, 1, 0.5); a <- runif(n); g <- runif(n, 0.1, 0.4)
    x <- data.frame(sim.uid = paste0("1#", seq_len(n), "#1"), nb.selective = ifelse(sel == 1, "true", "false"),
                    nb.alpha = a, nb.gamma = g, nb.d = runif(n), nb.sigma = runif(n, 1, 3), nb.omega = 0,
                    net.pathlength.pre.epidemic.av = ifelse(runif(n) < 0.1, 1000, runif(n, 2, 4)),
                    net.degree.pre.epidemic.av = 8, net.clustering.pre.epidemic.av = a / 2)
    x$net.dynamic.pct.rec <- pmin(100, pmax(0, 40 + effect * sel + 100 * g - 30 * (a - 0.5)^2 + rnorm(n, 0, 5)))
    write.table(x, file.path(d, "data", "nunnerbuskens", "simulation-summary.csv"), sep = ";",
                row.names = FALSE, quote = FALSE)
  }
  writeLines(c("nb.alpha.random=true", "nb.gamma.random=true", "nb.d.random=true", "nb.sigma.random=true",
               "nb.selective.random=true", "nb.r.sigma.random=true"),
             file.path(root, build, "config.properties.source"))
  writeLines("git commit      : 0000000", file.path(root, build, "batch-info.txt"))
}
make_build("buggy", 2.0, 1); make_build("fixed", 2.5, 2)
man <- bugcheck_manifest(paste0(root, "/"))
bc <- bugcheck_read(man, paste0(root, "/"))
check("both builds read: 4,000 runs each, runs keyed by shard + sim.uid",
      all(vapply(bc, function(x) nrow(x$runs), numeric(1)) == 4000) && !anyDuplicated(bc$buggy$runs$run))
check("covariates = the random parameters present in the summary (r.sigma is not)",
      identical(sort(bc$buggy$covariates), sort(c("nb.alpha", "nb.gamma", "nb.d", "nb.sigma"))) &&
        identical(bc$buggy$not_in_summary, "nb.r.sigma"))
runB <- bc$buggy$runs[bc$buggy$runs$connected, ]; runB$nb.N <- 80   # stands in for Run B's N = 80 runs
a <- bugcheck_analysis(bc, runB)
fx <- a$effects[a$effects$outcome == "net.dynamic.pct.rec" & a$effects$estimator == "adjusted", ]
check("adjusted effects near the injected 2.0 and 2.5 pp (alpha^2 in the model)",
      abs(fx$estimate[fx$build == "buggy"] - 2.0) < 0.5 && abs(fx$estimate[fx$build == "fixed"] - 2.5) < 0.5 &&
        a$alpha_squared)
d <- a$delta[a$delta$outcome == "net.dynamic.pct.rec" & a$delta$estimator == "adjusted", ]
check("Delta = fixed - buggy, SE from the summed variances",
      isTRUE(all.equal(d$estimate, diff(fx$estimate[match(c("buggy", "fixed"), fx$build)]))) &&
        isTRUE(all.equal(d$se, sqrt(sum(fx$se^2)))))
check("decision: inside [-1, 1] exactly when the CI lies in it",
      a$decision$inside == (a$decision$lo >= -1 && a$decision$hi <= 1))
check("connected runs only (the ~10 % with path length >= 100 excluded)",
      all(a$connected < a$runs) && all(abs(a$by_condition$excluded_pct - 10) < 3))
check("sanity rows: Run B, buggy and their difference for mean size and effect of s", nrow(a$sanity) == 6)
macro_keys <- function(mac) sub("^[^@]*@([^\\\\]+)\\\\endcsname.*$", "\\1",
                                 grep("csname bug@", mac, value = TRUE, fixed = TRUE))
required <- c("delta", "delta-ci", "eff-buggy", "eff-buggy-ci", "eff-fixed", "eff-fixed-ci", "runs-buggy", "runs-fixed")
mf <- write_bugcheck_macros(a, NULL, tempfile(fileext = ".tex")); mac <- readLines(mf); keys <- macro_keys(mac)
check("macro file: the required keys, each once; unknown keys print ??key?? and warn",
      all(required %in% keys) && !anyDuplicated(keys) &&
        any(grepl("??#1??", mac, fixed = TRUE)) && any(grepl("PackageWarning", mac, fixed = TRUE)))
cf <- write_bugcheck_csv(list(first = a), tempfile(fileext = ".csv"))
# effects: 2 builds x 2 outcomes x 2 estimators; Delta: 2 outcomes x 2 estimators
check("csv: effects, Delta, the five-parameter model and the sanity rows", nrow(read.csv(cf)) == 8 + 4 + 3 + 6)

cat("\n## extension: duplicate check and pooling\n")
first_root <- root
root <- file.path(tempdir(), "bugcheck2-test"); unlink(root, recursive = TRUE)
make_build("buggy", 2.0, 11); make_build("fixed", 2.5, 12)
ext <- bugcheck_read(bugcheck_manifest(paste0(root, "/")), paste0(root, "/"))
dup <- bugcheck_duplicate_check(bc, ext)
check("no repeated run between first batch and extension (independent draws)",
      all(dup$duplicates_across == 0 & dup$duplicates_within_extension == 0 & dup$same_parameters_across == 0))
pooled <- bugcheck_pool(bc, ext, dup)
check("pooled per build: 8,000 runs, keys unique, batch recorded",
      all(vapply(pooled, function(x) nrow(x$runs), numeric(1)) == 8000) && !anyDuplicated(pooled$buggy$runs$run) &&
        identical(sort(unique(pooled$fixed$runs$batch)), c("extension", "first")))
ap <- bugcheck_analysis(pooled, runB)
check("pooled analysis: smaller SE than the first batch alone",
      ap$delta$se[ap$delta$outcome == "net.dynamic.pct.rec" & ap$delta$estimator == "adjusted"] <
        a$delta$se[a$delta$outcome == "net.dynamic.pct.rec" & a$delta$estimator == "adjusted"])
ext_dup <- ext; ext_dup$buggy$runs <- rbind(ext_dup$buggy$runs, bc$buggy$runs[1, names(ext_dup$buggy$runs)])
dd <- bugcheck_duplicate_check(bc, ext_dup)
check("a run copied from the first batch is found, and pooling then stops",
      dd$duplicates_across[dd$build == "buggy"] == 1 &&
        inherits(tryCatch(bugcheck_pool(bc, ext_dup, dd), error = function(e) e), "error"))
mac2 <- readLines(write_bugcheck_macros(ap, a, tempfile(fileext = ".tex"))); k2 <- macro_keys(mac2)
check("macro file with both: pooled under the main keys, first batch under -first",
      all(c(required, paste0(required, "-first")) %in% k2) && !anyDuplicated(k2))
cf2 <- read.csv(write_bugcheck_csv(list(pooled = ap, first = a), tempfile(fileext = ".csv")))
check("csv with both: one block per batch", identical(unique(cf2$batch), c("pooled", "first")) && nrow(cf2) == 2 * 21)
unlink(c(root, first_root), recursive = TRUE)


cat("\n## pipeline targets\n")
ta <- if (has_data(c(BUGCHECK_ROOT, BUGCHECK2_ROOT), "bug check targets"))
  tryCatch(tar_read(bugcheck_effects), error = function(e) NULL) else FALSE
if (is.null(ta)) {
  cat("bugcheck_effects not built -- skipped\n")
} else if (!isFALSE(ta)) {
  check("real batches: 16,000 runs per build", all(ta$runs == 16000))
  check("real batches: alpha, gamma, d and sigma are among the covariates, alpha also squared",
        all(c("nb.alpha", "nb.gamma", "nb.d", "nb.sigma") %in% ta$covariates) && ta$alpha_squared)
  tp <- tryCatch(tar_read(bugcheck_pooled_effects), error = function(e) NULL)
  if (is.null(tp)) {
    cat("bugcheck_pooled_effects not built -- skipped\n")
  } else {
    td <- tar_read(bugcheck_duplicates)
    check("extension: 48,000 runs per build, no run repeated", all(td$runs_extension == 48000) &&
            all(td$duplicates_across == 0 & td$duplicates_within_extension == 0))
    check("pooled: 64,000 runs per build, same covariates as the first batch",
          all(tp$runs == 64000) && identical(tp$covariates, ta$covariates))
    k <- macro_keys(readLines(tar_read(bugcheck_macros)))
    check("macro file: pooled main keys and -first keys", all(c(required, paste0(required, "-first")) %in% k))
  }
}

done()
