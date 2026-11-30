# =====================================================================
# Design E: Bursztyn's structure with a CONTINUOUS covariate.
#
# Designs A and C use a binary or few-valued covariate, so stratification is
# available and the covariate route has no advantage to demonstrate. This
# design is the one that answers "why not just bin it": the covariate is
# Bursztyn's own baseline under-estimate (outside_wedge), which takes 174
# distinct values among 284 men.
#
# Everything except the sign pattern of the violation is taken from the data:
#
#   X                 resampled from the 284 observed values of outside_wedge
#   P(M=1 | D=0)      0.2414   (observed)
#   P(M=1 | D=1)      0.3741   (observed, > the control rate, so A2 holds)
#   P(Y=1 | M=1, d)   0.0571   (observed; equal across arms, sharp null holds
#                               for the 1-always-takers)
#   baseline q        0.0636   (observed control rate among M = 0)
#
# The one constructed object is where the sharp null is violated among the
# never-takers. Writing u = F_n(x) for the rank of a man's under-estimate,
#
#   P(Y=1 | D=0, M=0, x) = qbar - delta(u)/2
#   P(Y=1 | D=1, M=0, x) = qbar + delta(u)/2,      delta(u) = AMP*sin(4*pi*u)
#
# so the treatment raises applications among never-takers for some men and
# lowers it for others, by Bursztyn's own magnitude (AMP = 0.12 is the
# violation actually present in the data). Two full cycles means that a coarse
# binning of the covariate averages the two directions away inside each bin.
#
# E[delta] = 0 by construction, so the pooled partial densities satisfy the
# sharp-null inequality with slack and eta_0^pooled = 0 exactly, while
# eta_0(x) > 0 wherever delta(u) clears the mass lost to compliers.
#
# Arms:
#   oracle       the true A*(x), not feasible, included as the ceiling
#   cts_spline   ours, continuous X, logistic first stage in a spline basis
#   cts_forest   ours, continuous X, random-forest first stage
#   cts_glm      ours, continuous X, logistic first stage (cannot bend to sin)
#   binned_J     the discrete route: J quantile bins of the covariate
#   pooled       no covariates
# =====================================================================

suppressMessages({library(purrr); library(Rglpk)})

SRC <- Sys.getenv("TM_SRC", "R")
for (f in c("remove_missing_from_df.R", "lb_frac_affected.R",
            "lb_frac_affected_x.R", "lb_frac_affected_x_cts.R",
            "simulate_data_binaryM.R", "simulate_data_binaryM_x.R"))
  source(file.path(SRC, f))

DATA <- Sys.getenv("TM_DATA", "data/burstzyn_data.rda")

PM0  <- 0.2414      # P(M = 1 | D = 0), observed
PM1  <- 0.3741      # P(M = 1 | D = 1), observed
QBAR <- 0.0636      # control application rate among never-takers, observed
RAT  <- 0.0571      # application rate among the 1-always-takers, both arms
AMP  <- 0.12        # violation magnitude, the one present in Bursztyn
PD   <- 0.5

# ---------------------------------------------------------------- covariate
wedge_support <- function(path = DATA) {
  e <- new.env(); load(path, envir = e)
  bz <- get(ls(e)[1], envir = e)
  s <- bz[!is.na(bz$matched) & bz$matched == 1, ]
  s <- s[stats::complete.cases(
    s[, c("condition2", "signed_up_number", "applied_out_fl", "outside_wedge")]), ]
  w <- s$outside_wedge
  tb <- table(w)
  list(value = as.numeric(names(tb)),
       weight = as.numeric(tb) / length(w),
       n_obs = length(w))
}

# Rank of each distinct value under the empirical distribution, in (0, 1].
# Midpoint ranks so the two endpoints are not pinned at 0 and 1.
ranks_of <- function(weight) {
  cw <- cumsum(weight)
  cw - weight / 2
}

delta_of <- function(u, amp = AMP) amp * sin(4 * pi * u)

# ------------------------------------------------------------------- cells
# One cell per distinct value of the covariate. Each is a full specification
# of the four partial outcome distributions plus the two mediator rates, in
# the format simulate_data_binaryM_x and population_bound_binaryM_x expect.
cells_E <- function(sup, amp = AMP) {
  u <- ranks_of(sup$weight)
  dl <- delta_of(u, amp)
  q0 <- QBAR - dl / 2
  q1 <- QBAR + dl / 2
  stopifnot(all(q0 > 0), all(q1 > 0), all(q0 < 1), all(q1 < 1))
  lapply(seq_along(u), function(j) list(
    p_y_m1d1 = c(1 - RAT,   RAT),
    p_y_m1d0 = c(1 - RAT,   RAT),
    p_y_m0d1 = c(1 - q1[j], q1[j]),
    p_y_m0d0 = c(1 - q0[j], q0[j]),
    p_m_1    = PM1,
    p_m_0    = PM0,
    p_d      = PD))
}

truth_E <- function(sup, amp = AMP) {
  cl <- cells_E(sup, amp)
  population_bound_binaryM_x(cl, p_x = sup$weight, at_group = 0)
}

# -------------------------------------------------------------------- draw
dgp_E <- function(n, sup, amp = AMP) {
  cl <- cells_E(sup, amp)
  df <- simulate_data_binaryM_x(cl, p_x = sup$weight, n = n,
                                p_d = PD, yvalues = c(0, 1))
  df$wedge <- sup$value[df$x]        # the cell label becomes the real value
  df$const <- 1L
  df
}

# Natural-spline basis of the covariate, the first stage a single continuous
# covariate deserves. Jon's basis-function suggestion in operational form.
add_spline <- function(df, dfree = 8) {
  B <- splines::ns(df$wedge, df = dfree)
  cn <- paste0("s", seq_len(ncol(B)))
  df[cn] <- as.data.frame(unclass(B))
  attr(df, "spline_cols") <- cn
  df
}

# The true A*(x), computed from the design rather than estimated. Not a
# feasible estimator; it is the ceiling the feasible arms are measured against.
oracle_eta <- function(df, sup, inA, alpha = 0.05) {
  a <- inA[match(df$wedge, sup$value)]
  g <- as.numeric(df$y == 1 & df$m == 0 & a)
  n1 <- sum(df$d == 1); n0 <- sum(df$d == 0)
  if (n1 == 0 || n0 == 0) return(list(eta = NA_real_, eta_lcb = NA_real_))
  mu1 <- mean(g[df$d == 1]); mu0 <- mean(g[df$d == 0])
  est <- mu1 - mu0
  se <- sqrt(mu1 * (1 - mu1) / n1 + mu0 * (1 - mu0) / n0)
  list(eta = est, eta_lcb = max(est - stats::qnorm(1 - alpha) * se, 0))
}

oracle_set <- function(sup, amp = AMP) {
  dl <- delta_of(ranks_of(sup$weight), amp)
  (1 - PM1) * (QBAR + dl / 2) > (1 - PM0) * (QBAR - dl / 2)
}

bin_wedge <- function(df, J) {
  br <- stats::quantile(df$wedge, probs = seq(0, 1, length.out = J + 1),
                        na.rm = TRUE, type = 1)
  br[1] <- br[1] - 1e-9; br[length(br)] <- br[length(br)] + 1e-9
  df[[paste0("b", J)]] <- cut(df$wedge, breaks = unique(br),
                              include.lowest = TRUE)
  df
}

# --------------------------------------------------------------------- run
run_design_E <- function(n_grid = c(284, 1000, 4000),
                         J_grid = c(2, 4, 8),
                         n_reps = 200, amp = AMP, seed = 20261130) {
  sup <- wedge_support()
  tr  <- truth_E(sup, amp)
  cat(sprintf("covariate: %d distinct values among %d men\n",
              length(sup$value), sup$n_obs))
  cat(sprintf("truth: E[eta_0(X)] = %.5f, eta_0^pooled = %.5f\n",
              tr$eta_conditional, tr$eta_pooled))
  cat(sprintf("       max eta_0(x) = %.5f, share of cells with eta_0(x) > 0 = %.3f\n\n",
              max(tr$eta_by_cell), sum(sup$weight[tr$eta_by_cell > 1e-12])))

  inA <- oracle_set(sup, amp)
  set.seed(seed)
  rows <- list()
  for (n in n_grid) {
    acc <- list()
    for (r in seq_len(n_reps)) {
      df <- dgp_E(n, sup, amp)
      z <- list()
      z$oracle <- try(oracle_eta(df, sup, inA), silent = TRUE)
      ds <- add_spline(df)
      z$cts_spline <- try(lb_frac_affected_x_cts(ds, "d", "m", "y",
                            x = attr(ds, "spline_cols"),
                            at_group = 0, pi_true = PD, learner = "glm"),
                          silent = TRUE)
      z$cts_forest <- try(lb_frac_affected_x_cts(df, "d", "m", "y", x = "wedge",
                            at_group = 0, pi_true = PD, learner = "forest"),
                          silent = TRUE)
      z$cts_glm    <- try(lb_frac_affected_x_cts(df, "d", "m", "y", x = "wedge",
                            at_group = 0, pi_true = PD, learner = "glm"),
                          silent = TRUE)
      z$pooled     <- try(lb_frac_affected_x(df, "d", "m", "y", x = "const",
                            at_group = 0, method = "pooled_split"),
                          silent = TRUE)
      for (J in J_grid) {
        dj <- bin_wedge(df, J)
        z[[paste0("binned_", J)]] <- try(lb_frac_affected_x(dj, "d", "m", "y",
                            x = paste0("b", J), at_group = 0,
                            method = "split"), silent = TRUE)
      }
      for (nm in names(z)) {
        if (inherits(z[[nm]], "try-error")) next
        acc[[nm]] <- rbind(acc[[nm]], data.frame(
          eta = z[[nm]]$eta, lcb = z[[nm]]$eta_lcb))
      }
    }
    for (nm in names(acc)) {
      A <- acc[[nm]]
      target <- if (nm == "pooled") tr$eta_pooled else tr$eta_conditional
      rows[[length(rows) + 1]] <- data.frame(
        n = n, arm = nm, reps = nrow(A),
        mean_eta = mean(A$eta, na.rm = TRUE),
        mean_lcb = mean(A$lcb, na.rm = TRUE),
        power    = mean(A$lcb > 0, na.rm = TRUE),
        coverage = mean(A$lcb <= target + 1e-12, na.rm = TRUE))
    }
    cat(sprintf("  n = %5d done\n", n))
  }
  list(truth = tr, table = do.call(rbind, rows))
}

if (sys.nframe() == 0L) {
  out <- run_design_E(n_reps = as.integer(Sys.getenv("TM_REPS", "200")))
  dir.create("results", showWarnings = FALSE)
  write.csv(out$table, "results/design_E.csv", row.names = FALSE)
  cat("\n")
  print(out$table, row.names = FALSE, digits = 3)
}
