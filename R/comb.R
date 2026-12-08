# Linear combinations of the covariance parameters, for the comb argument of
# vc_ci and vc_test

# The comb argument as a matrix with one row per combination and
# one column per parameter in nms. Named columns are matched to nms; rows
# without names become comb1, comb2, ... known indexes the fixed parameters.
.comb_matrix <- function(comb, nms, known = NULL) {
  r <- length(nms)
  if (!is.numeric(comb) || !all(is.finite(comb))) {
    stop("comb should be a numeric vector or matrix with finite values",
         call. = FALSE)
  }
  if (!is.matrix(comb)) {
    comb <- matrix(comb, nrow = 1L, dimnames = list(NULL, names(comb)))
  }
  if (!is.null(colnames(comb))) {
    # Weight zero for parameters without a column
    full <- matrix(0, nrow(comb), r, dimnames = list(rownames(comb), NULL))
    full[, .parm_index(colnames(comb), nms, "parameters in comb")] <- comb
    comb <- full
  } else if (ncol(comb) != r) {
    stop("comb should have one weight per covariance parameter (", r,
         "), or weights named by parameter", call. = FALSE)
  }
  free <- comb != 0
  free[, known] <- FALSE
  if (any(rowSums(free) == 0)) {
    stop("each combination in comb needs a nonzero weight on a parameter ",
         "that is not in known", call. = FALSE)
  }
  rn <- rownames(comb)
  if (is.null(rn)) rn <- rep("", nrow(comb))
  rn[rn == ""] <- paste0("comb", which(rn == ""))
  dimnames(comb) <- list(rn, nms)
  comb
}

# The model in which the rows of comb are the coordinates idx, with inf the
# information inf_hat at the estimate in its coordinates. A row with weight
# one on a single parameter is that parameter. Any other row replaces a
# parameter outside known, chosen by QR with column pivoting of the weights
# times the parameters' standard errors with the others known.
.comb_model <- function(setup, comb, known = NULL, inf_hat = NULL) {
  free <- comb
  free[, known] <- 0
  if (qr(free)$rank < nrow(comb)) {
    stop("the rows of comb should be linearly independent in the parameters ",
         "that are not in known", call. = FALSE)
  }
  if (all(rowSums(comb != 0) == 1 & rowSums(comb) == 1)) {
    idx <- max.col(comb, "first")
    setup$names[idx] <- rownames(comb)
    return(list(model = setup, idx = idx, inf = inf_hat))
  }
  if (is.null(inf_hat)) {
    inf_hat <- setup$ll(setup$psi_hat, get_val = FALSE,
                        get_score = FALSE)$inf_mat
  }
  scaled <- sweep(free, 2, sqrt(diag(inf_hat)), "/")
  k <- qr(scaled, LAPACK = TRUE)$pivot[seq_len(nrow(comb))]
  .comb_setup(setup, comb, k, inf_hat)
}

# The model in coordinates phi = L psi, with L the identity with rows k
# replaced by the rows of comb. psi = M phi with M the inverse of L, so the
# score is M's and the information M'IM. Returns the model, idx = k, and
# inf, the information inf_hat in the coordinates phi.
.comb_setup <- function(setup, comb, k, inf_hat = NULL) {
  r <- setup$r
  L <- diag(r)
  L[k, ] <- comb
  M <- solve(L)
  ll_psi <- setup$ll
  ll <- function(phi, get_val = TRUE, get_score = TRUE, get_inf = TRUE,
                 expected = TRUE) {
    out <- ll_psi(as.vector(M %*% phi), get_val = get_val,
                  get_score = get_score, get_inf = get_inf,
                  expected = expected)
    if (get_score) out$score <- as.vector(crossprod(M, out$score))
    if (get_inf) out$inf_mat <- crossprod(M, out$inf_mat %*% M)
    out
  }
  phi_hat <- setup$psi_hat
  phi_hat[k] <- as.vector(comb %*% setup$psi_hat)

  # A feasible phi with the coordinates in fixed unchanged, or NULL; called
  # by .feasible_start. Sigma is linear in psi, so the feasible set is an
  # open convex cone: it is reached by a long enough move along a feasible
  # direction, and it contains the positive multiples of the estimate.
  start <- function(phi, fixed) {
    # Raising a free error variance moves psi along column r of M
    if (!(r %in% c(fixed, k)) && is.finite(.ll_value(M[, r], ll_psi))) {
      if (phi[r] <= 0) phi[r] <- phi_hat[r]
      for (i in 0:200) {
        if (is.finite(.ll_value(phi, ll))) return(phi)
        phi[r] <- 2 * phi[r]
      }
    }
    # With one fixed coordinate, the multiple of the estimate that has it
    scale <- if (length(fixed) == 1L) phi[fixed] / phi_hat[fixed] else NA
    if (is.finite(scale) && scale > 0) {
      out <- scale * phi_hat
      out[fixed] <- phi[fixed]
      if (is.finite(.ll_value(out, ll))) return(out)
    }
    NULL
  }

  setup$ll <- structure(ll, r = r)
  setup$psi_hat <- phi_hat
  setup$names[k] <- rownames(comb)
  setup$start <- start
  # A combination is not an entry of Psi; is_var is for the nonneg clamp
  re <- k[k < r]
  setup$structure$on_diag[, re] <- FALSE
  setup$structure$n_off[, re] <- 0
  setup$structure$is_var[k] <- apply(comb, 1, .comb_nonneg,
                                     Hlist = setup$Hlist)
  list(model = setup, idx = k,
       inf = if (!is.null(inf_hat)) crossprod(M, inf_hat %*% M))
}

# Whether a'psi >= 0 whenever Psi is positive semidefinite and psi_r >= 0.
# With n_j the number of ones in H_j, a'psi = tr(A Psi) + a_r psi_r for
# A = sum_j (a_j / n_j) H_j, so it suffices that a_r >= 0 and A is positive
# semidefinite.
.comb_nonneg <- function(a, Hlist) {
  r <- length(a)
  if (a[r] < 0) return(FALSE)
  A <- Reduce(`+`, Map(function(a_j, H) (a_j / Matrix::nnzero(H)) * H,
                       a[-r], Hlist))
  # A + eps I is positive definite iff I + A / eps is, which .sigma_pd tests;
  # eps lets a singular A pass despite rounding in the weights
  .sigma_pd(A / (1e-10 * max(abs(a))), Z = Matrix::Diagonal(nrow(A)))
}
