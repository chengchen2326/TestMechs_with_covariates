# =====================================================================
# O1(a): strong duality for the conditional program, discrete outcome.
#
# The conditional program of this paper is, at a fixed x,
#
#   eta_k(x) = min_gamma  sum_{z0,z1} c_k(z0,z1) gamma(z0,z1)
#       s.t.  sum_{z1} gamma(z0,z1) = P0(z0 | x)        for every z0
#             sum_{z0} gamma(z0,z1) = P1(z1 | x)        for every z1
#             gamma(z0,z1) = 0  whenever m1 < m0
#             gamma >= 0
#
# with z = (y, m) in Z = Y x M and
#
#   c_k(z0,z1) = 1{ m0 = m1 = m_k,  y0 != y1 }.
#
# Its dual assigns a multiplier to each marginal constraint:
#
#   max_{nu0,nu1}  sum_{z0} nu0(z0) P0(z0|x) + sum_{z1} nu1(z1) P1(z1|x)
#       s.t.  nu0(z0) + nu1(z1) <= c_k(z0,z1)   for every pair with m1 >= m0.
#
# CLAIM. When Y and M are finite, strong duality holds with no regularity
# condition whatever. The primal is a finite linear program; it is feasible
# whenever the mediator marginals satisfy first-order stochastic dominance
# (which is the testable content of Assumption 2), and it is bounded because
# c_k takes values in {0,1} and gamma is a probability measure. A feasible and
# bounded finite LP has an optimal dual solution with equal value. Nothing
# about continuity of the cost, compactness of the outcome space, or margin
# conditions enters.
#
# This matters because the paper's main result, E[eta_k(X)] >= eta_k, is a
# statement about the PRIMAL value, while the number the procedure reports is
# a DUAL value. A nonzero duality gap would be a fixed shortfall that no
# sample size closes, and the measured gains are small enough to be swallowed
# by one. Ji, Lei and Spector (2024) need regularity conditions because they
# cover continuous outcomes, where their route runs through Kantorovich
# duality on C(Y^2) and the cost must be continuous. Ours is an indicator and
# is not, but with a finite outcome space we never need that route.
#
# This script checks the claim numerically on the program as actually used:
# the cost above, the monotonicity support restriction, random marginals, and
# the Bursztyn calibration. It also verifies that the explicit dual pair used
# in the talk is feasible and attains the right value.
# =====================================================================

suppressMessages(library(Rglpk))

# ---------------------------------------------------------------- the pieces
# Z is indexed as (y, m) with y in 1..Q and m in 1..K, flattened column-major:
# index(y, m) = (m - 1) * Q + y.
zy <- function(Q, K) rep(seq_len(Q), times = K)
zm <- function(Q, K) rep(seq_len(K), each = Q)

cost_vec <- function(Q, K, k) {
  y <- zy(Q, K); m <- zm(Q, K); n <- Q * K
  C <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n))
    C[i, j] <- as.numeric(m[i] == k && m[j] == k && y[i] != y[j])
  C
}

allowed <- function(Q, K) {
  m <- zm(Q, K); n <- Q * K
  outer(seq_len(n), seq_len(n), function(i, j) m[j] >= m[i])
}

# ------------------------------------------------------------------- primal
solve_primal <- function(p0, p1, Q, K, k) {
  n <- Q * K
  C <- cost_vec(Q, K, k); A <- allowed(Q, K)
  obj <- as.vector(C)                       # gamma flattened column-major
  # row sums over z1 for each z0, then column sums over z0 for each z1
  rows <- matrix(0, 2 * n, n * n)
  for (i in seq_len(n)) rows[i, ((seq_len(n)) - 1) * n + i] <- 1   # sum_j g[i,j]
  for (j in seq_len(n)) rows[n + j, (j - 1) * n + seq_len(n)] <- 1 # sum_i g[i,j]
  ub <- ifelse(as.vector(A), 1, 0)          # forbidden pairs pinned to zero
  r <- Rglpk_solve_LP(obj = obj, mat = rows,
                      dir = rep("==", 2 * n), rhs = c(p0, p1),
                      max = FALSE,
                      bounds = list(lower = list(ind = seq_len(n * n),
                                                 val = rep(0, n * n)),
                                    upper = list(ind = seq_len(n * n),
                                                 val = ub)))
  list(status = r$status, value = r$optimum)
}

# --------------------------------------------------------------------- dual
solve_dual <- function(p0, p1, Q, K, k) {
  n <- Q * K
  C <- cost_vec(Q, K, k); A <- allowed(Q, K)
  idx <- which(A, arr.ind = TRUE)           # one constraint per allowed pair
  nc <- nrow(idx)
  mat <- matrix(0, nc, 2 * n)
  mat[cbind(seq_len(nc), idx[, 1])]     <- 1    # nu0(z0)
  mat[cbind(seq_len(nc), n + idx[, 2])] <- 1    # nu1(z1)
  rhs <- C[A]
  r <- Rglpk_solve_LP(obj = c(p0, p1), mat = mat,
                      dir = rep("<=", nc), rhs = rhs, max = TRUE,
                      bounds = list(lower = list(ind = seq_len(2 * n),
                                                 val = rep(-Inf, 2 * n))))
  list(status = r$status, value = r$optimum, nu = r$solution)
}

# ------------------------------------------------- the dual pair from slide 21
# nu1(z) = 1{y in A, m = m_k} - 1{m >= m_k},  nu0 = -nu1.
# Returns its objective value and whether it satisfies every dual constraint.
explicit_pair <- function(p0, p1, Q, K, k, Aset) {
  y <- zy(Q, K); m <- zm(Q, K); n <- Q * K
  nu1 <- as.numeric(y %in% Aset & m == k) - as.numeric(m >= k)
  nu0 <- -nu1
  C <- cost_vec(Q, K, k); AL <- allowed(Q, K)
  lhs <- outer(nu0, nu1, "+")
  viol <- max((lhs - C)[AL])
  list(value = sum(nu0 * p0) + sum(nu1 * p1), max_violation = viol)
}

# KR's closed form for the binary-mediator, k = 0 case, for cross-checking.
kr_closed_form_k0 <- function(p0, p1, Q, K) {
  stopifnot(K == 2)
  f0 <- p0[seq_len(Q)]; f1 <- p1[seq_len(Q)]   # the m = m_0 block
  max(sum(pmax(f1 - f0, 0)), 0)
}

# ------------------------------------------------------------ random draws
# Marginals on Z with the mediator marginals satisfying FOSD, which is what
# Assumption 2 implies and what makes the primal feasible.
draw_marginals <- function(Q, K) {
  a <- as.vector(stats::rgamma(K, 1)); a <- a / sum(a)        # P(M | D = 0)
  b <- a
  for (i in seq_len(K - 1)) {                                  # push mass up
    mv <- stats::runif(1, 0, b[i])
    b[i] <- b[i] - mv; b[i + 1] <- b[i + 1] + mv
  }
  mk <- function(w) {
    out <- numeric(Q * K)
    for (m in seq_len(K)) {
      g <- as.vector(stats::rgamma(Q, 1)); g <- g / sum(g)
      out[(m - 1) * Q + seq_len(Q)] <- w[m] * g
    }
    out
  }
  list(p0 = mk(a), p1 = mk(b))
}

# --------------------------------------------------------------------- main
run_checks <- function(n_draws = 300, seed = 20261130) {
  set.seed(seed)
  grid <- list(c(2, 2), c(3, 2), c(5, 2), c(3, 3), c(4, 3), c(3, 5))
  out <- list()
  for (g in grid) {
    Q <- g[1]; K <- g[2]
    gaps <- numeric(0); feas <- 0L; krdiff <- numeric(0)
    for (r in seq_len(n_draws)) {
      mm <- draw_marginals(Q, K)
      k <- sample(seq_len(K), 1)
      pr <- solve_primal(mm$p0, mm$p1, Q, K, k)
      du <- solve_dual(mm$p0, mm$p1, Q, K, k)
      if (pr$status != 0 || du$status != 0) next
      feas <- feas + 1L
      gaps <- c(gaps, abs(pr$value - du$value))
      if (K == 2 && k == 1)
        krdiff <- c(krdiff, abs(pr$value - kr_closed_form_k0(mm$p0, mm$p1, Q, K)))
    }
    out[[length(out) + 1]] <- data.frame(
      Q = Q, K = K, solved = feas,
      max_duality_gap = if (length(gaps)) max(gaps) else NA_real_,
      max_vs_KR = if (length(krdiff)) max(krdiff) else NA_real_)
  }
  do.call(rbind, out)
}

# The dual pair used in the talk, on the Bursztyn calibration.
check_talk_pair <- function() {
  Q <- 2; K <- 2; k <- 1                      # y in {0,1} -> 1:2, m0 is index 1
  PM0 <- 0.2414; PM1 <- 0.3741
  q0 <- 0.0636; q1 <- 0.1840; rat <- 0.0571   # observed rates
  p0 <- c((1 - PM0) * c(1 - q0, q0),  PM0 * c(1 - rat, rat))
  p1 <- c((1 - PM1) * c(1 - q1, q1),  PM1 * c(1 - rat, rat))
  pr <- solve_primal(p0, p1, Q, K, k)
  du <- solve_dual(p0, p1, Q, K, k)
  best <- NULL
  for (Aset in list(integer(0), 1L, 2L, c(1L, 2L))) {
    e <- explicit_pair(p0, p1, Q, K, k, Aset)
    tag <- if (length(Aset) == 0) "{}" else paste0("{", paste(Aset - 1, collapse = ","), "}")
    cat(sprintf("   A = %-5s  value = %+.10f   max constraint violation = %+.1e\n",
                tag, e$value, e$max_violation))
    if (e$max_violation <= 1e-12 && (is.null(best) || e$value > best)) best <- e$value
  }
  cat(sprintf("\n   primal          = %.10f\n", pr$value))
  cat(sprintf("   dual (LP)       = %.10f\n", du$value))
  cat(sprintf("   best feasible explicit pair = %.10f\n", best))
  cat(sprintf("   KR closed form  = %.10f\n", kr_closed_form_k0(p0, p1, Q, K)))
  cat(sprintf("   duality gap     = %.3e\n", abs(pr$value - du$value)))
}

if (sys.nframe() == 0L) {
  cat("=== random instances: primal vs dual ===\n")
  print(run_checks(n_draws = as.integer(Sys.getenv("TM_DRAWS", "300"))),
        row.names = FALSE, digits = 3)
  cat("\n=== the dual pair used in the talk, Bursztyn calibration ===\n")
  check_talk_pair()
}
