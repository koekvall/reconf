library(lme4)

fit_ri <- lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy, REML = TRUE)
fit_rs <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy, REML = TRUE)

# Fixed-step search, every step of length step_size, through the internal
# core; vc_ci always uses the accelerated search
ci_fixed_step <- function(fit, statistic = "score") {
  setup <- vc_model(fit)
  do.call(rbind, lapply(seq_len(setup$r), function(j)
    reconf:::.ci_lmer_core(setup, test_idx = j, accelerate = FALSE,
                           statistic = statistic)))
}

# ── vc_ci ────────────────────────────────────────────────────────────────────

test_that("vc_ci returns a named matrix with the estimates inside the bounds", {
  skip_on_cran()
  ci <- vc_ci(fit_rs)
  vc <- as.data.frame(VarCorr(fit_rs), order = "lower.tri")
  expect_s3_class(ci, "vc_ci")
  expect_identical(dimnames(ci),
                   list(c("var_(Intercept)|Subject",
                          "cov_Days.(Intercept)|Subject",
                          "var_Days|Subject", "var_Residual"),
                        c("estimate", "lower", "upper")))
  expect_equal(unname(ci[, "estimate"]), vc$vcov)
  expect_true(all(ci[, "lower"] < ci[, "estimate"] &
                    ci[, "estimate"] < ci[, "upper"]))
  # Lower bounds of variances are nonnegative by default
  expect_true(all(ci[is.na(vc$var2), "lower"] >= 0))
})

test_that("print and tidy methods work for confidence intervals", {
  skip_on_cran()
  ci <- vc_ci(fit_ri)
  expect_output(print(ci), paste("95% confidence intervals for",
                                 "variance-covariance parameters \\(score, REML\\)"))
  ci_r <- vc_ci(fit_ri, parm = 1L, statistic = "rlrt")
  expect_output(print(ci_r), "\\(rlrt, REML\\)")
  td <- tidy(ci)
  expect_s3_class(td, "data.frame")
  expect_equal(names(td), c("term", "estimate", "conf.low", "conf.high"))
  expect_equal(nrow(td), nrow(ci))
})

test_that("single-parameter score tests agree with the intervals", {
  skip_on_cran()
  # The test of psi_j = 0 uses the statistic the interval inverts, so it
  # rejects at level 0.05 iff 0 is outside the 95% interval
  ci <- vc_ci(fit_rs, nonneg = FALSE)
  for (j in 1:3) {
    st <- vc_test(fit_rs, parm = j)
    expect_identical(names(st$null.value), rownames(ci)[j])
    expect_identical(st$p.value < 0.05,
                     ci[j, "lower"] > 0 || ci[j, "upper"] < 0)
  }
})

test_that("on an ML fit the statistic has the critical value at the bounds", {
  skip_on_cran()
  fit_ml <- lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy,
                 REML = FALSE)
  ci <- vc_ci(fit_ml)
  expect_output(print(ci), "\\(score, ML\\)")
  for (j in 1:2) for (bound in c("lower", "upper")) {
    st <- vc_test(fit_ml, parm = j, null_value = ci[j, bound])
    expect_equal(st$statistic[["S"]], qchisq(0.95, 1), tolerance = 1e-3)
  }
})

test_that("accelerated and fixed-step searches agree", {
  skip_on_cran()
  # Both searches resolve the crossing to within one step_size (SE/40), so
  # bounds must agree to that resolution. Guards the secant step and the
  # regula-falsi refinement against sign errors in the slope, which degrade
  # one search direction only.
  ci_a <- vc_ci(fit_ri)
  ci_f <- ci_fixed_step(fit_ri)
  expect_equal(as.numeric(ci_a), as.numeric(ci_f), tolerance = 1e-3)
})

# ── several parameters ───────────────────────────────────────────────────────

test_that("a subset of parameters, by name or index, matches the full call", {
  skip_on_cran()
  ci_all <- vc_ci(fit_rs)
  ci_sub <- vc_ci(fit_rs, parm = c("var_Days|Subject", "var_Residual"))
  expect_identical(rownames(ci_sub), c("var_Days|Subject", "var_Residual"))
  expect_equal(unclass(ci_sub)[, ], unclass(ci_all)[3:4, ],
               ignore_attr = TRUE)
  expect_equal(unclass(vc_ci(fit_rs, parm = c(3L, 4L)))[, ],
               unclass(ci_sub)[, ], ignore_attr = TRUE)
  # One parameter gives a matrix with one row
  ci_one <- vc_ci(fit_rs, parm = 1L)
  expect_identical(dim(ci_one), c(1L, 3L))
  expect_equal(as.numeric(ci_one), as.numeric(ci_all[1, ]))
  expect_error(vc_ci(fit_rs, parm = "var_Hours|Subject"), "unknown parm")
})

test_that("onestep CIs agree with full profiling on sleepstudy", {
  skip_on_cran()
  ci_full <- vc_ci(fit_rs)
  ci_one  <- vc_ci(fit_rs, onestep = TRUE)
  expect_equal(ci_one, ci_full, tolerance = 0.05)
})

# ── nonneg clamping ──────────────────────────────────────────────────────────
# A small model whose random-effect variance estimate is positive and near
# zero, so that the unclamped intervals extend below zero

make_tiny_var_fit <- function(seed = 11L) {
  set.seed(seed)
  n_grp <- 6L
  n_obs <- 4L
  grp   <- factor(rep(seq_len(n_grp), each = n_obs))
  # Effectively no random effect: small signal relative to residual
  b     <- rnorm(n_grp, sd = 0.05)
  y     <- b[grp] + rnorm(n_grp * n_obs, sd = 1)
  dat   <- data.frame(y = y, grp = grp)
  suppressMessages(suppressWarnings(
    lmer(y ~ 1 + (1 | grp), data = dat, REML = TRUE)
  ))
}

test_that("nonneg cuts a variance's interval at zero and nothing else", {
  skip_on_cran()
  fit <- make_tiny_var_fit()
  for (statistic in c("score", "rlrt")) {
    # The score upper bound is infinite, with a warning
    ci_on  <- suppressWarnings(vc_ci(fit, parm = 1L, statistic = statistic))
    ci_off <- suppressWarnings(vc_ci(fit, parm = 1L, statistic = statistic,
                                     nonneg = FALSE))
    expect_identical(ci_on[1, "lower"], 0)
    expect_lt(ci_off[1, "lower"], 0)
    expect_identical(ci_on[1, "upper"], ci_off[1, "upper"])
  }
})

test_that("nonneg does not clamp covariance parameters", {
  skip_on_cran()
  # fit_rs has a random-intercept/slope covariance at index 2.
  ci_on  <- vc_ci(fit_rs, nonneg = TRUE)
  ci_off <- vc_ci(fit_rs, nonneg = FALSE)
  expect_equal(ci_on[2, ], ci_off[2, ])
})

# ── statistic = "rlrt" ───────────────────────────────────────────────────────

test_that("rlrt intervals are finite and bracket the estimates", {
  skip_on_cran()
  ci <- vc_ci(fit_rs, statistic = "rlrt")
  expect_true(all(is.finite(ci)))
  expect_true(all(ci[, "lower"] <= ci[, "estimate"]))
  expect_true(all(ci[, "estimate"] <= ci[, "upper"]))
})

test_that("rlrt and score intervals roughly agree on sleepstudy", {
  skip_on_cran()
  # The statistics are first-order equivalent and all estimates in this fit
  # are interior. The tolerance is half the score interval's width because
  # rlrt upper bounds for variances are tighter (1562 vs 2331 for the
  # intercept variance); sign errors or a wrong reference maximum shift
  # bounds by far more.
  ci_r <- vc_ci(fit_rs, statistic = "rlrt")
  ci_s <- vc_ci(fit_rs, statistic = "score")
  width <- ci_s[, "upper"] - ci_s[, "lower"]
  expect_true(all(abs(ci_r - ci_s) / width < 0.5))
})

test_that("rlrt intervals do not depend on which other parameters are requested", {
  skip_on_cran()
  # One reference maximum is shared across the requested parameters
  ci_all <- vc_ci(fit_ri, statistic = "rlrt")
  ci_one <- vc_ci(fit_ri, parm = 2L, statistic = "rlrt")
  expect_equal(as.numeric(ci_all[2, ]), as.numeric(ci_one[1, ]),
               tolerance = 1e-6)
})

test_that("rlrt: accelerated and fixed-step searches agree", {
  skip_on_cran()
  ci_a <- vc_ci(fit_ri, statistic = "rlrt")
  ci_f <- ci_fixed_step(fit_ri, statistic = "rlrt")
  expect_equal(as.numeric(ci_a), as.numeric(ci_f), tolerance = 1e-3)
})

test_that("rlrt rejects onestep = TRUE", {
  skip_on_cran()
  expect_error(vc_ci(fit_ri, parm = 1L, statistic = "rlrt",
                       onestep = TRUE),
               "onestep")
})

# ── boundary behavior: negative extended-set estimate ────────────────────────
# Partial group-centering (c = 0.5) induces negative within-group correlation
# with implied psi1/psi2 around -0.19, inside the feasibility bound
# psi1 > -psi2/n_obs, so the extended-set estimate of the group variance is
# negative while lme4 reports 0. The rlrt interval then lies
# entirely below zero and its intersection with [0, Inf) is empty.

make_neg_icc_fit <- function(seed = 3L, n_grp = 40L, n_obs = 4L) {
  set.seed(seed)
  grp <- factor(rep(seq_len(n_grp), each = n_obs))
  e   <- rnorm(n_grp * n_obs)
  y   <- e - 0.5 * ave(e, grp)
  suppressMessages(suppressWarnings(
    lmer(y ~ 1 + (1 | grp), data = data.frame(y = y, grp = grp), REML = TRUE)
  ))
}

test_that("rlrt: empty nonneg intersection gives NA bounds with a warning", {
  skip_on_cran()
  fit <- make_neg_icc_fit()
  expect_warning(
    ci <- vc_ci(fit, parm = 1L, statistic = "rlrt"),
    "no nonnegative values")
  expect_true(is.na(ci[1, "lower"]))
  expect_true(is.na(ci[1, "upper"]))
})

test_that("rlrt: unclamped boundary interval lies entirely below zero", {
  skip_on_cran()
  fit <- make_neg_icc_fit()
  ci <- suppressWarnings(
    vc_ci(fit, parm = 1L, statistic = "rlrt", nonneg = FALSE))
  expect_lt(ci[1, "lower"], ci[1, "upper"])
  expect_lt(ci[1, "upper"], 0)
})

test_that("rlrt: a negative maximizer with an interval reaching above zero", {
  skip_on_cran()
  # The estimate is zero and the maximizer over the extended set is negative;
  # the interval without the cut is about (-0.37, 0.91)
  fit <- make_tiny_var_fit(seed = 7L)
  expect_warning(ci <- vc_ci(fit, parm = 1L, statistic = "rlrt"),
                 "is negative .*The lower bound is truncated at 0")
  expect_warning(ci_off <- vc_ci(fit, parm = 1L, statistic = "rlrt",
                                 nonneg = FALSE),
                 "is negative")
  expect_identical(ci[1, "lower"], 0)
  expect_lt(ci_off[1, "lower"], 0)
  expect_gt(ci_off[1, "upper"], 0)
  expect_identical(ci[1, "upper"], ci_off[1, "upper"])
})

test_that("score: origin outside the confidence set restarts and reports NA", {
  skip_on_cran()
  # The signed score at the estimate exceeds the critical value, so the
  # search restarts from the extended-set maximizer and the nonneg
  # intersection is empty.
  fit <- make_neg_icc_fit()
  w <- character()
  ci <- withCallingHandlers(
    vc_ci(fit, parm = 1L, statistic = "score"),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("beyond the critical value", w)))
  expect_true(any(grepl("no nonnegative values", w)))
  expect_true(is.na(ci[1, "lower"]) && is.na(ci[1, "upper"]))
})

test_that("score: unclamped boundary interval lies entirely below zero", {
  skip_on_cran()
  fit <- make_neg_icc_fit()
  ci <- suppressWarnings(
    vc_ci(fit, parm = 1L, statistic = "score", nonneg = FALSE))
  expect_lt(ci[1, "lower"], ci[1, "upper"])
  expect_lt(ci[1, "upper"], 0)
})

# ── no lme4 objects past the setup ───────────────────────────────────────────

test_that("intervals from a model built from matrices match the lme4 path", {
  skip_on_cran()
  m <- reconf:::.lmer_matrices(fit_rs)
  setup <- reconf:::.make_setup(Y = m$Y, X = m$X, Z = m$Z,
                                Hlist = reconf:::get_Hlist_lmer(fit_rs),
                                REML = TRUE,
                                psi_hat = reconf:::get_psi_hat_lmer(fit_rs))
  # The variances, found from the structure matrices alone
  vc <- as.data.frame(VarCorr(fit_rs), order = "lower.tri")
  expect_identical(setup$structure$is_var, is.na(vc$var2))
  ci_m <- do.call(rbind, lapply(seq_len(setup$r), function(j)
    reconf:::.ci_lmer_core(setup, test_idx = j)))
  expect_identical(rownames(ci_m), paste0("psi", 1:4))
  expect_identical(as.numeric(ci_m), as.numeric(vc_ci(fit_rs)))
})

# ── weights and offsets ──────────────────────────────────────────────────────

test_that("prior weights are handled exactly via the W^(1/2) transformation", {
  skip_on_cran()
  set.seed(7)
  w <- runif(nrow(sleepstudy), 0.2, 5)
  for (reml in c(TRUE, FALSE)) {
    fitw <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy,
                 REML = reml, weights = w)
    m <- reconf:::.lmer_matrices(fitw)
    psi <- reconf:::get_psi_hat_lmer(fitw)
    ll <- reconf:::make_loglik(Y = m$Y, X = m$X, Z = m$Z,
                               Hlist = reconf:::get_Hlist_lmer(fitw),
                               REML = reml)(psi, get_inf = FALSE)
    # Value matches logLik() up to the weight-transformation Jacobian
    expect_equal(ll$value + 0.5 * sum(log(w)), as.numeric(logLik(fitw)),
                 tolerance = 1e-6)
    # Score vanishes at the weighted estimates
    expect_lt(max(abs(ll$score)), 1e-2)
  }
  # CI machinery runs on a weighted fit and brackets the estimate
  fitw <- lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy, weights = w)
  ci <- vc_ci(fitw, parm = 1L)
  mle <- as.data.frame(VarCorr(fitw), order = "lower.tri")$vcov[1]
  expect_lt(ci[1, "lower"], mle)
  expect_gt(ci[1, "upper"], mle)
})

# ── argument checks ──────────────────────────────────────────────────────────

test_that("vc_ci rejects arguments the search would otherwise swallow", {
  skip_on_cran()
  # Inside the search an error in a profile evaluation counts as an
  # infeasible point, so a misnamed or invalid argument must be rejected
  # up front rather than turn into an infinite interval
  expect_error(vc_ci(fit_ri, parm = 1L, check = FALSE), "unused argument")
  expect_error(vc_ci(fit_ri, parm = 1L, minimize = FALSE), "unused argument")
  expect_error(vc_ci(fit_ri, parm = 1L, expected = "yes"), "single logical")
  expect_error(vc_ci(fit_ri, parm = 1L, nonneg = NA), "single logical")
  expect_error(vc_ci(fit_ri, parm = 1L, step_size = 0), "step_size")
  expect_error(vc_ci(fit_ri, parm = 1L, step_size = c(1, 2)), "step_size")
  expect_error(vc_ci(fit_ri, parm = 1L, known = 1L), "should not overlap")
  expect_error(vc_ci(fit_ri, known = 1:2), "every parameter is in known")
  # Allowed optimizer settings pass through
  ci <- vc_ci(fit_ri, parm = 1L, iterlim = 50L, warn_nonconv = FALSE)
  expect_true(all(is.finite(ci)))
})

test_that("the default parm excludes known parameters", {
  skip_on_cran()
  ci <- vc_ci(fit_rs, known = "cov_Days.(Intercept)|Subject")
  expect_identical(rownames(ci), c("var_(Intercept)|Subject",
                                   "var_Days|Subject", "var_Residual"))
  expect_equal(unclass(ci)[1, ],
               unclass(vc_ci(fit_rs, parm = 1L, known = 2L))[1, ])
})

test_that("with known parameters the bounds solve the defining equations", {
  skip_on_cran()
  m <- vc_model(fit_rs)
  ll <- vc_loglik(m)
  crit <- qchisq(0.95, 1)
  ll_hat <- ll(m$psi_hat)$value
  at <- function(b) replace(m$psi_hat, 1, b)
  # Every other parameter known: nothing to maximize over
  ci_s <- vc_ci(m, parm = 1L, known = 2:4)
  ci_r <- vc_ci(m, parm = 1L, known = 2:4, statistic = "rlrt")
  # One known: the two others maximized over by a general-purpose optimizer
  ci_k <- vc_ci(m, parm = 1L, known = 2L, statistic = "rlrt")
  ll_prof <- function(b) {
    -optim(m$psi_hat[3:4], function(th) {
      -ll(c(b, m$psi_hat[2], th), get_score = FALSE, get_inf = FALSE)$value
    }, control = list(reltol = 1e-12))$value
  }
  for (bound in c("lower", "upper")) {
    out <- ll(at(ci_s[1, bound]))
    expect_equal(out$score[[1]]^2 / out$information[1, 1], crit,
                 tolerance = 1e-3)
    expect_equal(2 * (ll_hat - ll(at(ci_r[1, bound]))$value), crit,
                 tolerance = 1e-3)
    expect_equal(2 * (ll_hat - ll_prof(ci_k[1, bound])), crit,
                 tolerance = 1e-3)
  }
})

test_that("a statistic that levels off gives an infinite bound and a warning", {
  skip_on_cran()
  # The sample factor has 6 levels: as its variance grows, the signed score
  # statistic tends to -sqrt((6 - 1) / 2) = -1.58, short of -1.96, so the
  # 95% upper bound is infinite whatever the search distance
  fit <- lmer(diameter ~ (1 | plate) + (1 | sample), Penicillin)
  expect_warning(ci <- vc_ci(fit, parm = "var_(Intercept)|sample"),
                 "levels off")
  expect_identical(ci[1, "upper"], Inf)
  expect_true(is.finite(ci[1, "lower"]))
})

# ── steps the search cannot take ─────────────────────────────────────────────

test_that("a search with no feasible next step warns and returns its limit", {
  skip_on_cran()
  # The parameter set is the first parameter at its estimate
  m0 <- vc_model(fit_rs)
  m <- m0
  m$ll <- structure(function(psi, ...) {
    if (psi[1] == m0$psi_hat[1]) return(m0$ll(psi, ...))
    list(value = -Inf, score = numeric(4), inf_mat = matrix(0, 4, 4))
  }, r = 4L)
  w <- capture_warnings(ci <- vc_ci(m, parm = 1L, nonneg = FALSE))
  expect_identical(unname(ci[1, c("lower", "upper")]), c(-Inf, Inf))
  expect_length(w, 2L)
  expect_match(w, "No feasible starting point was found for the next step")
  # A model with a start function of its own warns at the cut at zero too
  m$start <- function(phi, fixed) NULL
  w <- capture_warnings(ci <- vc_ci(m, parm = 1L))
  expect_identical(unname(ci[1, c("lower", "upper")]), c(0, Inf))
  expect_match(w, "No feasible starting point", all = TRUE)
  expect_true(any(grepl("lower search; returning 0", w)))
})

test_that("the search stops short of evaluations that fail", {
  skip_on_cran()
  # The score is undefined above 1.5 times the estimate of the first
  # parameter, below the upper bound
  m0 <- vc_model(fit_rs)
  m <- m0
  m$ll <- structure(function(psi, get_val = TRUE, get_score = TRUE,
                             get_inf = TRUE, expected = TRUE) {
    out <- m0$ll(psi, get_val = get_val, get_score = get_score,
                 get_inf = get_inf, expected = expected)
    if (get_score && psi[1] > 1.5 * m0$psi_hat[1]) out$score[] <- NaN
    out
  }, r = 4L)
  expect_warning(ci <- vc_ci(m, parm = 1L, num_points = 100),
                 "upper bound not found")
  expect_identical(ci[1, "upper"], Inf)
  expect_identical(ci[1, "lower"], vc_ci(m0, parm = 1L)[1, "lower"])
})

# ── offsets ──────────────────────────────────────────────────────────────────

test_that("offsets are subtracted before the analysis", {
  skip_on_cran()
  set.seed(8)
  off <- runif(nrow(sleepstudy), -10, 10)
  fito <- lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy,
               REML = TRUE, offset = off)
  m <- reconf:::.lmer_matrices(fito)
  psi <- reconf:::get_psi_hat_lmer(fito)
  ll <- reconf:::make_loglik(Y = m$Y, X = m$X, Z = m$Z,
                             Hlist = reconf:::get_Hlist_lmer(fito),
                             REML = TRUE)(psi, get_inf = FALSE)
  expect_equal(ll$value, as.numeric(logLik(fito)), tolerance = 1e-6)
  expect_lt(max(abs(ll$score)), 1e-2)
})
