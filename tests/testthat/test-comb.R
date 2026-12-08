library(lme4)

fit_rs <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy)
m_rs <- vc_model(fit_rs)

# A boundary fit: the interval for the intercept variance is cut at zero
set.seed(3)
dat_b <- data.frame(g = gl(15, 6), x = rep(0:5, 15))
dat_b$y <- 1 + 0.5 * dat_b$x + 0.3 * rnorm(15)[dat_b$g] + rnorm(90)
fit_b <- suppressMessages(suppressWarnings(lmer(y ~ x + (x | g), dat_b)))

# The model with the combination with weights a as coordinate k, and its
# interval
comb_at <- function(setup, a, k) {
  reconf:::.comb_setup(setup, rbind(comb = a), k)$model
}
ci_at <- function(setup, a, k, ...) {
  reconf:::.ci_lmer_core(comb_at(setup, a, k), test_idx = k, ...)
}

# ── the change of coordinates ────────────────────────────────────────────────

test_that("a combination matches the model with combined H matrices", {
  # Replacing psi_1 by a'psi gives H_1 / a_1 and H_j - (a_j / a_1) H_1
  a <- c(1, 10, 25, 0)
  H <- m_rs$Hlist
  Ht <- lapply(list(H[[1]], H[[2]] - 10 * H[[1]], H[[3]] - 25 * H[[1]]),
               methods::as, "generalMatrix")
  mm <- reconf:::.lmer_matrices(fit_rs)
  ll_H <- reconf:::make_loglik(mm$Y, mm$X, mm$Z, Ht, REML = TRUE)
  cs <- comb_at(m_rs, a, 1L)
  expect_equal(cs$psi_hat, c(sum(a * m_rs$psi_hat), m_rs$psi_hat[-1]))
  phi <- cs$psi_hat * c(1.3, 0.9, 1.1, 0.95)
  for (expected in c(TRUE, FALSE)) {
    out <- cs$ll(phi, expected = expected)
    ref <- ll_H(phi, expected = expected)
    expect_equal(out$value, ref$value, tolerance = 1e-12)
    expect_equal(out$score, as.vector(ref$score), tolerance = 1e-10)
    expect_equal(unname(as.matrix(out$inf_mat)), unname(ref$inf_mat),
                 tolerance = 1e-10)
  }
})

test_that("derivatives with weight on the error variance are correct", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  cs <- comb_at(m_rs, c(1, 0, 0, 1), 4L)
  val <- function(phi) cs$ll(phi, get_score = FALSE, get_inf = FALSE)$value
  phi <- cs$psi_hat * c(1.2, 0.8, 1.1, 0.9)
  out <- cs$ll(phi, expected = FALSE)
  expect_equal(numDeriv::grad(val, phi), out$score, tolerance = 1e-4)
  expect_equal(-numDeriv::hessian(val, phi), unname(as.matrix(out$inf_mat)),
               tolerance = 1e-4)
})

# ── intervals ────────────────────────────────────────────────────────────────

test_that("a unit weight reproduces the parameter's interval", {
  skip_on_cran()
  ci_c <- vc_ci(m_rs, comb = rbind(c(0, 0, 1, 0), c(0, 0, 0, 1)))
  ci_p <- vc_ci(m_rs, parm = 3:4)
  expect_s3_class(ci_c, "vc_ci")
  expect_identical(rownames(ci_c), c("comb1", "comb2"))
  expect_equal(as.numeric(ci_c), as.numeric(ci_p), tolerance = 1e-12)
  # With a known parameter, and with the likelihood ratio statistic
  expect_equal(as.numeric(vc_ci(m_rs, comb = c(0, 0, 1, 0), known = 2)),
               as.numeric(vc_ci(m_rs, parm = 3, known = 2)),
               tolerance = 1e-12)
  expect_equal(
    as.numeric(vc_ci(m_rs, comb = c(0, 0, 1, 0), statistic = "rlrt")),
    as.numeric(vc_ci(m_rs, parm = 3, statistic = "rlrt")),
    tolerance = 1e-12
  )
})

test_that("the interval is the same for every replaced parameter", {
  skip_on_cran()
  # Bounds are located to within step_size along different search paths
  a <- c(1, 10, 25, 0)
  ci <- do.call(rbind, lapply(1:3, function(k) ci_at(m_rs, a, k)))
  expect_equal(ci[, "estimate"], rep(sum(a * m_rs$psi_hat), 3),
               ignore_attr = TRUE)
  expect_equal(ci[2, ], ci[1, ], tolerance = 1e-3)
  expect_equal(ci[3, ], ci[1, ], tolerance = 1e-3)
  # With weight on the error variance, score and likelihood ratio
  a <- c(1, 0, 0, 1)
  expect_equal(ci_at(m_rs, a, 4L), ci_at(m_rs, a, 1L), tolerance = 1e-3)
  expect_equal(ci_at(m_rs, a, 4L, statistic = "rlrt"),
               ci_at(m_rs, a, 1L, statistic = "rlrt"), tolerance = 1e-3)
})

test_that("a known parameter is not replaced", {
  skip_on_cran()
  # With psi_1 known, 2 psi_1 + psi_r is psi_r plus a constant
  ci_c <- vc_ci(m_rs, comb = c(2, 0, 0, 1), known = 1)
  ci_p <- vc_ci(m_rs, parm = 4, known = 1)
  expect_equal(as.numeric(ci_c), 2 * m_rs$psi_hat[1] + as.numeric(ci_p),
               tolerance = 1e-3)
})

test_that("the replaced parameter is chosen in units of standard errors", {
  skip_on_cran()
  # The model with the slope variance in units of 1e-8: replacing it, which
  # has the larger weight, loses the other parameters to rounding
  s <- c(1, 1e-4, 1e-8, 1)
  m_s <- m_rs
  m_s$ll <- structure(function(phi, get_val = TRUE, get_score = TRUE,
                               get_inf = TRUE, expected = TRUE) {
    out <- m_rs$ll(phi / s, get_val = get_val, get_score = get_score,
                   get_inf = get_inf, expected = expected)
    if (get_score) out$score <- as.vector(out$score) / s
    if (get_inf) out$inf_mat <- out$inf_mat / tcrossprod(s)
    out
  }, r = 4L)
  m_s$psi_hat <- m_rs$psi_hat * s
  a <- c(1, 0, 1.0001, 0)
  expect_identical(reconf:::.comb_model(m_s, rbind(comb = a))$idx, 1L)
  expect_equal(as.numeric(vc_ci(m_s, comb = a)),
               as.numeric(vc_ci(m_rs, comb = a * s)), tolerance = 1e-6)
})

test_that("twice a variance has twice its interval, cut at zero or not", {
  skip_on_cran()
  m_b <- vc_model(fit_b)
  for (nonneg in c(TRUE, FALSE)) {
    ci_p <- suppressWarnings(vc_ci(m_b, parm = 1, nonneg = nonneg))
    ci_c <- suppressWarnings(vc_ci(m_b, comb = c(2, 0, 0, 0),
                                   nonneg = nonneg))
    expect_equal(as.numeric(ci_c), 2 * as.numeric(ci_p), tolerance = 1e-8)
    if (nonneg) {
      expect_identical(as.numeric(ci_c[1, "lower"]), 0)
    } else {
      expect_lt(ci_c[1, "lower"], 0)
    }
  }
})

# ── tests ────────────────────────────────────────────────────────────────────

test_that("vc_test with comb matches the test of the parameters", {
  # A unit weight is the parameter; twice a parameter at twice the value
  expect_identical(vc_test(m_rs, comb = c(1, 0, 0, 0))$statistic,
                   vc_test(m_rs, parm = 1)$statistic)
  expect_equal(vc_test(m_rs, comb = c(0, 0, 2, 0), null_value = 40)$statistic,
               vc_test(m_rs, parm = 3, null_value = 20)$statistic,
               tolerance = 1e-6)
  # Sum and difference of the variances jointly, against the two variances
  joint <- vc_test(m_rs, comb = rbind(sum = c(1, 0, 1, 0), c(1, 0, -1, 0)),
                   null_value = c(700, 500))
  expect_equal(joint$statistic,
               vc_test(m_rs, parm = c(1, 3), null_value = c(600, 100))$statistic,
               tolerance = 1e-6)
  expect_identical(joint$parameter, c(df = 2L))
  expect_identical(joint$null.value, c(sum = 700, comb2 = 500))
})

test_that("vc_ci with comb names the rows and inverts the test of vc_test", {
  skip_on_cran()
  comb <- rbind(total = c(1, 0, 0, 1), day5 = c(1, 10, 25, 0))
  ci <- vc_ci(m_rs, comb = comb)
  expect_identical(rownames(ci), c("total", "day5"))
  expect_identical(tidy(ci)$term, c("total", "day5"))
  expect_equal(ci[, "estimate"], as.vector(comb %*% m_rs$psi_hat),
               ignore_attr = TRUE)
  # The statistic has the critical value at the bounds
  for (i in 1:2) for (bound in c("lower", "upper")) {
    res <- vc_test(m_rs, comb = comb[i, , drop = FALSE],
                   null_value = ci[i, bound])
    expect_equal(res$statistic[["S"]], qchisq(0.95, 1), tolerance = 1e-3)
  }
})

# ── which combinations are variances ─────────────────────────────────────────

test_that("combinations nonnegative on the parameter set are variances", {
  is_var <- function(a) reconf:::.comb_nonneg(a, m_rs$Hlist)
  # Weights on (var_int, cov, var_slope, var_res)
  expect_true(is_var(c(1, 0, 0, 1)))
  expect_true(is_var(c(1, 10, 25, 0)))     # Var(b0 + 5 b1)
  expect_true(is_var(c(0, 0, 0, 2)))
  expect_false(is_var(c(1, 0, -1, 0)))
  expect_false(is_var(c(1, 2.5, 1, 0)))
  expect_false(is_var(c(1, 0, 0, -1)))
  # Rank one weights with rounding error in the products
  x <- 0.1 + 0.2
  expect_true(is_var(c(1, -2 * x, x^2, 0)))
  # Recorded for the nonneg clamp
  is_var_k <- function(a) comb_at(m_rs, a, 1L)$structure$is_var[1]
  expect_true(is_var_k(c(1, 10, 25, 0)))
  expect_false(is_var_k(c(1, 0, -1, 0)))
})

test_that("the variance rule is exact for a shared variance and covariance", {
  # Three effects with variance v and covariance c: the block is positive
  # semidefinite iff -v / 2 <= c <= v, so a_v v + a_c c >= 0 there iff
  # -a_v <= a_c <= 2 a_v
  H <- list(Matrix::Diagonal(12),
            kronecker(Matrix::Diagonal(4), matrix(1, 3, 3) - diag(3)))
  is_var <- function(a) reconf:::.comb_nonneg(a, H)
  expect_true(is_var(c(1, 2, 0)))
  expect_true(is_var(c(1, -1, 0)))
  expect_true(is_var(c(1, 0.5, 3)))
  expect_false(is_var(c(1, 2.1, 0)))
  expect_false(is_var(c(1, -1.1, 0)))
})

# ── helpers and argument checks ──────────────────────────────────────────────

test_that("a feasible start is constructed for a combination", {
  fs <- reconf:::.feasible_start
  # Without weight on the error variance, by raising the error variance
  cs <- comb_at(m_rs, c(1, 10, 25, 0), 1L)
  phi <- replace(cs$psi_hat, 1, 100)
  expect_identical(cs$ll(phi)$value, -Inf)
  out <- fs(phi, fixed = 1L, cs)
  expect_true(is.finite(cs$ll(out)$value))
  expect_identical(out[1:3], phi[1:3])
  expect_gt(out[4], phi[4])
  # With weight on it, by scaling the estimate
  cs <- comb_at(m_rs, c(1, 0, 0, 1), 1L)
  phi <- replace(cs$psi_hat, 1, 0.01 * cs$psi_hat[1])
  expect_identical(cs$ll(phi)$value, -Inf)
  expect_equal(fs(phi, fixed = 1L, cs), 0.01 * cs$psi_hat)
  # Neither applies to a null value of zero or with a second fixed coordinate
  expect_null(fs(replace(phi, 1, 0), fixed = 1L, cs))
  expect_null(fs(phi, fixed = 1:2, cs))
  expect_error(vc_test(m_rs, comb = c(1, 0, 0, 1)),
               "No feasible starting point was found")
})

test_that("comb is validated", {
  nms <- m_rs$names
  cm <- reconf:::.comb_matrix
  expect_identical(cm(c(1, 0, 0, 1), nms),
                   matrix(c(1, 0, 0, 1), 1, dimnames = list("comb1", nms)))
  # Named columns in another order, and a row without a name
  named <- rbind(a = c(2, 1), c(0, 3))
  colnames(named) <- c("var_Residual", "var_Days|Subject")
  expect_identical(cm(named, nms),
                   matrix(c(0, 0, 0, 0, 1, 3, 2, 0), 2,
                          dimnames = list(c("a", "comb2"), nms)))
  expect_error(vc_ci(m_rs, parm = 1, comb = c(1, 0, 0, 1)), "parm or comb")
  expect_error(vc_test(m_rs, parm = 1, comb = c(1, 0, 0, 1)), "parm or comb")
  expect_error(vc_test(m_rs, comb = rbind(c(1, 0, 1, 0), c(2, 0, 2, 0))),
               "linearly independent")
  expect_error(vc_ci(m_rs, comb = c(1, 1)), "one weight per covariance")
  expect_error(vc_ci(m_rs, comb = c(a = 1, var_Residual = 1)),
               "unknown parameters in comb: a")
  expect_error(vc_ci(m_rs, comb = c(var_Residual = 1, var_Residual = 1)),
               "duplicate")
  expect_error(vc_ci(m_rs, comb = rbind(c(1, 0, 0, 1), 0)), "nonzero weight")
  expect_error(vc_ci(m_rs, comb = c(1, 0, 0, 1), known = c(1, 4)),
               "nonzero weight")
  expect_error(vc_ci(m_rs, comb = c(1, NA, 0, 1)), "finite")
  expect_error(vc_ci(m_rs, comb = "var_Residual"), "numeric vector or matrix")
})
