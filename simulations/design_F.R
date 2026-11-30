# =====================================================================
# Design F: Bursztyn's whole covariate vector.
#
# Design E put the signal in a single continuous covariate and found that
# stratification still wins: 174 distinct values bin into four cells of about
# seventy men each, which is plenty. So continuity on its own does not make
# the discrete route infeasible, and the paper should not claim that it does.
#
# What does make it infeasible is the joint support of the covariate VECTOR
# together with not knowing which coordinate carries the signal. Design F is
# that case. The covariate is Bursztyn's whole vector, resampled a row at a
# time so its joint distribution is the one in the data:
#
#   outside_wedge   174 values     age            18 values
#   education         9 values     children       10 values
#   college_deg       2 values
#
# The outcome process is exactly Design E's: the violation among never-takers
# runs upward for some men and downward for others, indexed by the rank of the
# under-estimate, with E[delta] = 0. Because eta_0(x) depends on x only
# through the under-estimate, the truth is unchanged from Design E,
# E[eta_0(X)] = 0.0223 against a pooled bound of exactly zero. Only the
# difficulty of recovering it changes, which is the point of the comparison.
#
# Arms:
#   oracle          the true A*(x). Not feasible, the ceiling.
#   binned_signal   bins the under-estimate and nothing else. ALSO AN ORACLE:
#                   it has been told which coordinate matters.
#   binned_all      bins every coordinate and interacts them. This is the
#                   discrete route as actually available to an analyst who
#                   does not know where the signal is.
#   cts_spline      ours. Spline in the under-estimate, linear in the rest.
#                   Told nothing.
#   pooled          no covariates.
#
# The comparison that matters is cts_spline against binned_all. Both are
# feasible; binned_signal and oracle are reported to show what is being left
# on the table and by how much.
# =====================================================================

suppressMessages({library(purrr); library(Rglpk); library(haven)})

SRC <- Sys.getenv("TM_SRC", "R")
for (f in c("remove_missing_from_df.R", "lb_frac_affected.R",
            "lb_frac_affected_x.R", "lb_frac_affected_x_cts.R",
            "simulate_data_binaryM.R", "simulate_data_binaryM_x.R"))
  source(file.path(SRC, f))

DATA <- Sys.getenv("TM_DATA", "data/burstzyn_data.rda")

PM0  <- 0.2414
PM1  <- 0.3741
QBAR <- 0.0636
RAT  <- 0.0571
AMP  <- 0.12
PD   <- 0.5

COVS   <- c("outside_wedge", "age", "education", "children", "college_deg")
SIGNAL <- "outside_wedge"
J_ALL  <- 3     # bins per coordinate when every coordinate is binned
J_SIG  <- 4     # bins when only the signal coordinate is binned

# First-stage settings for the spline arm, chosen by a sweep at n = 4000 over
# split_frac in {0.3, 0.5, 0.7} and spline df in {4, 8, 12}; see the header of
# simulations/results/design_F.csv. Power was 0.15 to 0.47 across the grid and
# coverage never fell below 0.98, which is the model-agnostic claim in
# miniature: the first stage moves power and leaves validity alone. The
# optimum is at MORE stage-1 data than the binary designs want, where an
# earlier sweep put split_frac at 0.2 to 0.3. A first stage with a harder
# function to learn needs more of the sample to learn it.
SPLIT_FRAC <- 0.7
SPLINE_DF  <- 8

# --------------------------------------------------------- covariate vectors
# Whole rows, so the joint distribution of the covariates is Bursztyn's own.
# Rows missing a coordinate are dropped; age is the only one with gaps.
cov_rows <- function(path = DATA) {
  e <- new.env(); load(path, envir = e)
  bz <- get(ls(e)[1], envir = e)
  s <- bz[!is.na(bz$matched) & bz$matched == 1, ]
  s <- s[stats::complete.cases(
    s[, c("condition2", "signed_up_number", "applied_out_fl", COVS)]), ]
  strip <- function(v) as.numeric(unclass(haven::zap_labels(v)))
  Z <- as.data.frame(lapply(s[, COVS, drop = FALSE], strip))
  names(Z) <- COVS
  key <- do.call(paste, c(Z, sep = "|"))
  tb <- table(key)
  idx <- match(names(tb), key)
  list(Z = Z[idx, , drop = FALSE],
       weight = as.numeric(tb) / length(key),
       n_obs = length(key))
}

# Rank of the signal coordinate under the empirical distribution of MEN, not
# of distinct rows, so the sine is spread evenly over the population.
signal_rank <- function(rows) {
  v <- rows$Z[[SIGNAL]]
  o <- order(v)
  u <- numeric(length(v))
  u[o] <- cumsum(rows$weight[o]) - rows$weight[o] / 2
  u
}

delta_of <- function(u, amp = AMP) amp * sin(4 * pi * u)

cells_F <- function(rows, amp = AMP) {
  dl <- delta_of(signal_rank(rows), amp)
  q0 <- QBAR - dl / 2
  q1 <- QBAR + dl / 2
  stopifnot(all(q0 > 0), all(q1 > 0), all(q0 < 1), all(q1 < 1))
  lapply(seq_along(dl), function(j) list(
    p_y_m1d1 = c(1 - RAT,   RAT),
    p_y_m1d0 = c(1 - RAT,   RAT),
    p_y_m0d1 = c(1 - q1[j], q1[j]),
    p_y_m0d0 = c(1 - q0[j], q0[j]),
    p_m_1    = PM1,
    p_m_0    = PM0,
    p_d      = PD))
}

truth_F <- function(rows, amp = AMP)
  population_bound_binaryM_x(cells_F(rows, amp), p_x = rows$weight, at_group = 0)

oracle_set <- function(rows, amp = AMP) {
  dl <- delta_of(signal_rank(rows), amp)
  (1 - PM1) * (QBAR + dl / 2) > (1 - PM0) * (QBAR - dl / 2)
}

dgp_F <- function(n, rows, amp = AMP) {
  df <- simulate_data_binaryM_x(cells_F(rows, amp), p_x = rows$weight, n = n,
                                p_d = PD, yvalues = c(0, 1))
  j <- df$x
  df <- cbind(df[, c("d", "m", "y")], rows$Z[j, , drop = FALSE])
  rownames(df) <- NULL
  df$row_id <- j
  df$const  <- 1L
  df
}

# ------------------------------------------------------------------- arms
oracle_eta <- function(df, inA, alpha = 0.05) {
  g <- as.numeric(df$y == 1 & df$m == 0 & inA[df$row_id])
  n1 <- sum(df$d == 1); n0 <- sum(df$d == 0)
  if (n1 < 2 || n0 < 2) return(list(eta = NA_real_, eta_lcb = NA_real_))
  mu1 <- mean(g[df$d == 1]); mu0 <- mean(g[df$d == 0])
  est <- mu1 - mu0
  se <- sqrt(mu1 * (1 - mu1) / n1 + mu0 * (1 - mu0) / n0)
  list(eta = est, eta_lcb = max(est - stats::qnorm(1 - alpha) * se, 0))
}

qbin <- function(v, J) {
  if (length(unique(v)) <= J) return(factor(v))
  br <- stats::quantile(v, probs = seq(0, 1, length.out = J + 1), type = 1)
  br <- unique(br)
  br[1] <- br[1] - 1e-9; br[length(br)] <- br[length(br)] + 1e-9
  cut(v, breaks = br, include.lowest = TRUE)
}

add_spline <- function(df, dfree = SPLINE_DF) {
  B <- splines::ns(df[[SIGNAL]], df = dfree)
  cn <- paste0("s", seq_len(ncol(B)))
  df[cn] <- as.data.frame(unclass(B))
  attr(df, "spline_cols") <- c(cn, setdiff(COVS, SIGNAL))
  df
}

# --------------------------------------------------------------------- run
run_design_F <- function(n_grid = c(284, 1000, 4000),
                         n_reps = 200, amp = AMP, seed = 20261130) {
  rows <- cov_rows()
  tr   <- truth_F(rows, amp)
  inA  <- oracle_set(rows, amp)
  cat(sprintf("covariate vector: %d distinct rows among %d men\n",
              nrow(rows$Z), rows$n_obs))
  cat(sprintf("joint support if every coordinate is binned at %d: %d cells\n",
              J_ALL, J_ALL^4 * 2))
  cat(sprintf("truth: E[eta_0(X)] = %.5f, eta_0^pooled = %.5f\n\n",
              tr$eta_conditional, tr$eta_pooled))

  set.seed(seed)
  rws <- list()
  for (n in n_grid) {
    acc <- list(); cellcount <- list()
    for (r in seq_len(n_reps)) {
      df <- dgp_F(n, rows, amp)
      z <- list()
      z$oracle <- try(oracle_eta(df, inA), silent = TRUE)

      ds <- add_spline(df)
      z$cts_spline <- try(lb_frac_affected_x_cts(ds, "d", "m", "y",
                            x = attr(ds, "spline_cols"),
                            at_group = 0, pi_true = PD, learner = "glm",
                            split_frac = SPLIT_FRAC),
                          silent = TRUE)

      dsig <- df; dsig$bsig <- qbin(df[[SIGNAL]], J_SIG)
      z$binned_signal <- try(lb_frac_affected_x(dsig, "d", "m", "y",
                            x = "bsig", at_group = 0, method = "split"),
                            silent = TRUE)

      dall <- df
      bc <- character(0)
      for (cc in COVS) {
        nm <- paste0("b_", cc)
        dall[[nm]] <- qbin(df[[cc]], J_ALL)
        bc <- c(bc, nm)
      }
      z$binned_all <- try(lb_frac_affected_x(dall, "d", "m", "y",
                            x = bc, at_group = 0, method = "split"),
                          silent = TRUE)

      z$pooled <- try(lb_frac_affected_x(df, "d", "m", "y", x = "const",
                            at_group = 0, method = "pooled_split"),
                      silent = TRUE)

      for (nm in names(z)) {
        if (inherits(z[[nm]], "try-error")) next
        acc[[nm]] <- rbind(acc[[nm]], data.frame(
          eta = z[[nm]]$eta, lcb = z[[nm]]$eta_lcb,
          cells = if (is.null(z[[nm]]$n_cells)) NA_real_ else z[[nm]]$n_cells))
      }
    }
    for (nm in names(acc)) {
      A <- acc[[nm]]
      target <- if (nm == "pooled") tr$eta_pooled else tr$eta_conditional
      rws[[length(rws) + 1]] <- data.frame(
        n = n, arm = nm, reps = nrow(A),
        mean_eta = mean(A$eta, na.rm = TRUE),
        mean_lcb = mean(A$lcb, na.rm = TRUE),
        power    = mean(A$lcb > 0, na.rm = TRUE),
        coverage = mean(A$lcb <= target + 1e-12, na.rm = TRUE),
        cells    = mean(A$cells, na.rm = TRUE))
    }
    cat(sprintf("  n = %5d done\n", n))
  }
  list(truth = tr, table = do.call(rbind, rws))
}

if (sys.nframe() == 0L) {
  out <- run_design_F(n_reps = as.integer(Sys.getenv("TM_REPS", "200")))
  dir.create("simulations/results", showWarnings = FALSE, recursive = TRUE)
  write.csv(out$table, "simulations/results/design_F.csv", row.names = FALSE)
  cat("\n")
  print(out$table, row.names = FALSE, digits = 3)
}
