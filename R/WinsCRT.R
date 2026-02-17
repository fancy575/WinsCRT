# ============================================================
# WinsCRT: Cluster-randomized win statistics for prioritized event-log outcomes
# Author: Xi Fang (x.fang@yale.edu), Fan Li (fan.f.li@yale.edu)
#
# Requires C++ kernels already compiled/available:
#   - win_core_fast_cpp()
#   - win_core_tc_fast_cpp()
#
# Data format (longitudinal event log):
#   cluster : cluster id
#   subject : subject id (within cluster)
#   trt     : cluster-level treatment indicator (0/1)
#   time    : event/censoring time
#   status  : prioritized event type code
#             0 = censor/terminal no event
#             positive integers: LARGER value = HIGHER priority
#               (equivalently, smaller value = lower priority)
#
# Supported estimands:
#   WD   = Win Difference
#   WR   = Win Ratio
#   WO   = Win Odds
#   DOOR = Probability of win with ties split 1/2
#
# Supported methods (exact names):
#   - "wald_score"
#   - "wald_u"
#   - "wald_jk"
#   - "perm"
#   - "fs"
#   - "jel"
# ============================================================
#' @useDynLib WinsCRT, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# -------------------------
# Utilities
# -------------------------
.stop <- function(...) stop(..., call. = FALSE)
.match <- function(x, choices) match.arg(x, choices)

.p_from_stat <- function(stat, alternative, df = NULL) {
  if (!is.finite(stat)) return(NA_real_)
  alternative <- match.arg(alternative, c("two.sided","greater","less"))
  if (is.null(df)) {
    if (alternative == "two.sided") return(2 * stats::pnorm(-abs(stat)))
    if (alternative == "greater")   return(stats::pnorm(-stat))
    if (alternative == "less")      return(stats::pnorm(stat))
  } else {
    if (alternative == "two.sided") return(2 * stats::pt(-abs(stat), df = df))
    if (alternative == "greater")   return(stats::pt(-stat, df = df))
    if (alternative == "less")      return(stats::pt(stat, df = df))
  }
  NA_real_
}

.crit_val <- function(alpha = 0.05, alternative = "two.sided", df = NULL) {
  alternative <- match.arg(alternative, c("two.sided","greater","less"))
  if (alternative == "two.sided") {
    a2 <- alpha / 2
    if (is.null(df)) return(stats::qnorm(1 - a2))
    return(stats::qt(1 - a2, df = df))
  } else {
    if (is.null(df)) return(stats::qnorm(1 - alpha))
    return(stats::qt(1 - alpha, df = df))
  }
}

.null0 <- function(estimand) {
  switch(estimand,
         WD   = 0,
         WR   = 1,
         WO   = 1,
         DOOR = 0.5,
         .stop("Unknown estimand: ", estimand))
}

# Native-scale delta map
.delta_var_from_varWD <- function(varWD, WD, pi_tie, estimand) {
  if (!is.finite(varWD)) return(NA_real_)
  if (estimand == "WD")   return(varWD)
  if (estimand == "DOOR") return((0.5)^2 * varWD)

  if (estimand == "WO") {
    d <- 2 / (1 - WD)^2
    return(d^2 * varWD)
  }

  if (estimand == "WR") {
    a <- (1 - pi_tie)
    x <- WD / a
    dWRdx <- 2 / (1 - x)^2
    dx <- 1 / a
    d <- dWRdx * dx
    return(d^2 * varWD)
  }

  .stop("Unknown estimand: ", estimand)
}

# log-scale derivatives (pi_tie fixed)
.dlogWO_dWD <- function(WD) {
  if (!is.finite(WD)) return(NA_real_)
  if (abs(WD) >= 1) return(NA_real_)
  2 / (1 - WD^2)
}

.dlogWR_dWD <- function(WD, pi_tie) {
  if (!is.finite(WD) || !is.finite(pi_tie)) return(NA_real_)
  a <- 1 - pi_tie
  if (!is.finite(a) || a <= 0) return(NA_real_)
  if (abs(WD) >= a) return(NA_real_)
  2 * a / (a^2 - WD^2)
}

.est_from_WD_tie <- function(WD, pi_tie) {
  pi_win  <- 0.5 * ((1 - pi_tie) + WD)
  pi_loss <- 0.5 * ((1 - pi_tie) - WD)

  WR <- if (pi_loss > 0 && pi_win > 0) pi_win / pi_loss else NA_real_
  WO <- if ((pi_loss + 0.5*pi_tie) > 0 && (pi_win + 0.5*pi_tie) > 0)
    (pi_win + 0.5*pi_tie) / (pi_loss + 0.5*pi_tie) else NA_real_
  DOOR <- pi_win + 0.5*pi_tie

  list(WD = WD, WR = WR, WO = WO, DOOR = DOOR,
       pi_win = pi_win, pi_loss = pi_loss, pi_tie = pi_tie)
}

.tau_from_totals <- function(WLdiff, Tties, denom, estimand) {
  WD <- WLdiff / denom
  pi_tie <- Tties / denom
  .est_from_WD_tie(WD, pi_tie)[[estimand]]
}

# -------------------------
# Data checks
# -------------------------
.validate_data <- function(data, cluster, subject, trt, time, status) {
  if (!is.data.frame(data)) .stop("data must be a data.frame.")
  for (nm in c(cluster, subject, trt, time, status)) {
    if (!nm %in% names(data)) .stop("Missing column: ", nm)
  }

  st <- data[[status]]
  if (any(is.na(st))) .stop("status has NA.")
  if (any(st < 0)) .stop("status must be >=0; 0 reserved for censor/no-event.")
  st_int <- as.integer(st)
  if (any(st != st_int)) .stop("status must be integer-coded (0,1,2,...).")
  if (!any(st_int > 0L)) .stop("No event types found (status > 0).")

  if (any(is.na(data[[time]]))) .stop("time has NA.")
  if (!is.numeric(data[[time]])) .stop("time must be numeric.")

  tr <- as.integer(data[[trt]])
  if (any(!tr %in% c(0L, 1L), na.rm = TRUE)) .stop("trt must be coded 0/1.")

  # trt constant within cluster
  cl <- as.character(data[[cluster]])
  split_tr <- split(tr, cl)
  ok <- vapply(split_tr, function(z) length(unique(z[!is.na(z)])) == 1L, logical(1))
  if (!all(ok)) .stop("trt must be constant within cluster.")

  ord <- order(data[[cluster]], data[[subject]], data[[time]], data[[status]])
  data[ord, , drop = FALSE]
}

# -------------------------
# Core builders
# -------------------------
cw_core <- function(data, cluster, subject, time, status, strict = TRUE) {
  if (!is.data.frame(data)) .stop("data must be a data.frame")
  for (nm in c(cluster, subject, time, status)) if (!nm %in% names(data)) .stop("Missing column: ", nm)

  st <- as.integer(data[[status]])
  if (any(is.na(st))) .stop("status has NA")
  if (any(st < 0L)) .stop("status must be >= 0")
  K <- suppressWarnings(max(st[st > 0L], na.rm = TRUE))
  if (!is.finite(K) || K < 1L) .stop("No event types found (status>0).")

  subj_id <- interaction(data[[cluster]], data[[subject]], drop = TRUE)
  subj_idx <- as.integer(subj_id)
  nsubj <- nlevels(subj_id)

  clus_f <- factor(data[[cluster]])
  clus_idx_rows <- as.integer(clus_f)

  out <- win_core_fast_cpp(
    subj    = subj_idx,
    cluster = clus_idx_rows,
    time    = as.numeric(data[[time]]),
    status  = st,
    nsubj   = nsubj,
    K       = K,
    strict  = isTRUE(strict)
  )

  core <- list(
    S = out$S,
    N = out$N_clust,
    Tmat = out$Tmat,
    Umat = out$Umat,
    K = out$K,
    cluster_levels = levels(clus_f),
    nsubj = nsubj
  )
  class(core) <- "cw_core"
  core
}

cw_core_tc <- function(data, cluster, subject, trt, time, status, strict = TRUE) {
  if (!is.data.frame(data)) .stop("data must be a data.frame")
  for (nm in c(cluster, subject, trt, time, status)) if (!nm %in% names(data)) .stop("Missing column: ", nm)

  st <- as.integer(data[[status]])
  if (any(is.na(st))) .stop("status has NA")
  if (any(st < 0L)) .stop("status must be >= 0")
  K <- suppressWarnings(max(st[st > 0L], na.rm = TRUE))
  if (!is.finite(K) || K < 1L) .stop("No event types found (status>0).")

  subj_id <- interaction(data[[cluster]], data[[subject]], drop = TRUE)
  subj_idx <- as.integer(subj_id)
  nsubj <- nlevels(subj_id)

  clus_f <- factor(data[[cluster]])
  clus_idx_rows <- as.integer(clus_f)

  trt_rows <- as.integer(data[[trt]])
  if (any(!trt_rows %in% c(0L,1L), na.rm = TRUE)) .stop("trt must be coded 0/1")

  out <- win_core_tc_fast_cpp(
    subj    = subj_idx,
    cluster = clus_idx_rows,
    trt     = trt_rows,
    time    = as.numeric(data[[time]]),
    status  = st,
    nsubj   = nsubj,
    K       = K,
    strict  = isTRUE(strict)
  )

  core <- c(out, list(cluster_levels = levels(clus_f)))
  class(core) <- "cw_core_tc"
  core
}

cw_A <- function(data, cluster, trt) {
  clus_f <- factor(data[[cluster]])
  trt_rows <- as.integer(data[[trt]])
  if (any(!trt_rows %in% c(0L,1L), na.rm = TRUE)) .stop("trt must be coded 0/1")
  A <- tapply(trt_rows, as.integer(clus_f), function(z) {
    u <- unique(z)
    if (length(u) != 1) .stop("trt must be constant within cluster")
    u
  })
  as.integer(A)
}

cw_est <- function(core, A, keep = NULL) {
  if (!inherits(core, "cw_core")) .stop("core must be from cw_core().")
  A <- as.integer(A)
  if (length(A) != length(core$S)) .stop("A length must equal number of clusters.")

  keep_mask <- rep(TRUE, length(core$S))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    if (any(is.na(m))) .stop("Unknown keep clusters: ", paste(keep[is.na(m)], collapse = ", "))
    keep_mask <- rep(FALSE, length(core$S)); keep_mask[m] <- TRUE
  }

  idx1 <- which(A == 1L & keep_mask)
  idx0 <- which(A == 0L & keep_mask)
  if (length(idx1) < 1 || length(idx0) < 1) .stop("Need >=1 treated and >=1 control cluster after filtering.")

  n1 <- sum(core$N[idx1]); n0 <- sum(core$N[idx0])
  denom <- n1 * n0
  if (denom <= 0) .stop("No treated/control subjects after filtering.")

  WLdiff <- sum(core$S[idx1])
  WD <- WLdiff / denom
  Tties <- sum(core$Tmat[idx1, idx0, drop = FALSE])
  pi_tie <- Tties / denom

  est <- .est_from_WD_tie(WD, pi_tie)
  est$n1 <- n1; est$n0 <- n0; est$denom <- denom
  est$M1 <- length(idx1); est$M0 <- length(idx0)
  est
}

# -------------------------
# Methods
# -------------------------

cw_wald_score <- function(core, A, estimand, null, alternative, use_t, keep) {
  est <- cw_est(core, A, keep = keep)

  keep_mask <- rep(TRUE, length(core$S))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    keep_mask <- rep(FALSE, length(core$S)); keep_mask[m] <- TRUE
  }
  idx1 <- which(A == 1L & keep_mask)
  idx0 <- which(A == 0L & keep_mask)

  M1 <- length(idx1); M0 <- length(idx0); M <- M1 + M0
  if (M1 < 2 || M0 < 2) .stop("Need at least 2 clusters per arm for wald_score.")
  q <- M1 / M

  v1 <- stats::var(core$S[idx1])
  v0 <- stats::var(core$S[idx0])
  varWD <- ((M * q * (1 - q) / est$denom)^2) * (v1 / (q * M) + v0 / ((1 - q) * M))

  if (estimand %in% c("WR","WO")) {
    tau_hat <- est[[estimand]]
    df <- if (isTRUE(use_t)) (M - 2) else NULL

    if (!is.finite(tau_hat) || tau_hat <= 0) {
      se <- stat <- p <- ci_lo <- ci_hi <- NA_real_
    } else {
      log_tau <- log(tau_hat)
      null_log <- log(null)

      dlog <- if (estimand == "WO") .dlogWO_dWD(est$WD) else .dlogWR_dWD(est$WD, est$pi_tie)
      varLog <- (dlog^2) * varWD
      se <- sqrt(varLog)

      stat <- (log_tau - null_log) / se
      p <- .p_from_stat(stat, alternative, df)

      zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)
      ci_lo <- exp(log_tau - zcrit * se)
      ci_hi <- exp(log_tau + zcrit * se)
    }

    return(list(
      method = "Wald (cluster-score; log-scale for ratios)",
      estimate = tau_hat, se = se, statistic = stat,
      df = if (is.null(df)) NA_real_ else df,
      p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
      se_scale = "log",
      details = list(est = est, varWD = varWD)
    ))
  }

  varTau <- .delta_var_from_varWD(varWD, est$WD, est$pi_tie, estimand)
  se <- sqrt(varTau)
  stat <- (est[[estimand]] - null) / se
  df <- if (isTRUE(use_t)) (M - 2) else NULL
  p <- .p_from_stat(stat, alternative, df)

  zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)
  ci_lo <- est[[estimand]] - zcrit * se
  ci_hi <- est[[estimand]] + zcrit * se

  list(
    method = "Wald (cluster-score)",
    estimate = est[[estimand]], se = se, statistic = stat,
    df = if (is.null(df)) NA_real_ else df,
    p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
    se_scale = "native",
    details = list(est = est, varWD = varWD)
  )
}

cw_wald_u <- function(core_tc, estimand, null, alternative, use_t) {
  denom <- core_tc$n1 * core_tc$n0
  pi_win  <- core_tc$W / denom
  pi_loss <- core_tc$L / denom
  WD <- pi_win - pi_loss
  pi_tie <- core_tc$T / denom

  tau_hat <- switch(estimand,
                    WD   = WD,
                    WR   = if (pi_win > 0 && pi_loss > 0) pi_win / pi_loss else NA_real_,
                    WO   = if ((pi_win + 0.5*pi_tie) > 0 && (pi_loss + 0.5*pi_tie) > 0)
                      (pi_win + 0.5*pi_tie)/(pi_loss + 0.5*pi_tie) else NA_real_,
                    DOOR = pi_win + 0.5*pi_tie)

  Acl <- as.integer(core_tc$A_clust)
  Ncl <- as.integer(core_tc$N_clust)
  M1 <- sum(Acl == 1L); M0 <- sum(Acl == 0L)
  if (M1 < 2 || M0 < 2) .stop("Need at least 2 clusters per arm for wald_u.")

  subj_clust <- as.integer(core_tc$subj_cluster)
  subj_trt   <- as.integer(core_tc$subj_trt)

  SW <- SL <- CW <- CL <- numeric(length(Ncl))
  tw <- core_tc$t_win; tl <- core_tc$t_loss
  cw <- core_tc$c_twin; cl <- core_tc$c_tloss

  for (s in seq_along(subj_clust)) {
    c <- subj_clust[s]
    if (subj_trt[s] == 1L) {
      SW[c] <- SW[c] + tw[s]
      SL[c] <- SL[c] + tl[s]
    } else {
      CW[c] <- CW[c] + cw[s]
      CL[c] <- CL[c] + cl[s]
    }
  }

  G <- cbind(
    ifelse(Acl == 1L, SW / core_tc$n0 - Ncl * pi_win,
           CW / core_tc$n1 - Ncl * pi_win),
    ifelse(Acl == 1L, SL / core_tc$n0 - Ncl * pi_loss,
           CL / core_tc$n1 - Ncl * pi_loss)
  )

  Sigma1 <- stats::cov(G[Acl == 1L, , drop = FALSE])
  Sigma0 <- stats::cov(G[Acl == 0L, , drop = FALSE])

  Nbar1 <- mean(Ncl[Acl == 1L])
  Nbar0 <- mean(Ncl[Acl == 0L])

  Sigma_U  <- (Nbar0^2 / M1) * Sigma1 + (Nbar1^2 / M0) * Sigma0
  Sigma_pi <- Sigma_U / (Nbar1 * Nbar0)^2

  df <- if (isTRUE(use_t)) (M1 + M0 - 2) else NULL

  if (estimand %in% c("WR","WO")) {
    if (!is.finite(tau_hat) || tau_hat <= 0) {
      se <- stat <- p <- ci_lo <- ci_hi <- NA_real_
    } else {
      if (estimand == "WR") {
        tau_log <- log(pi_win) - log(pi_loss)
        grad <- c(1/pi_win, -1/pi_loss)
      } else {
        c0 <- 0.5 * pi_tie
        tau_log <- log(pi_win + c0) - log(pi_loss + c0)
        grad <- c(1/(pi_win + c0), -1/(pi_loss + c0))
      }

      varLog <- as.numeric(t(grad) %*% Sigma_pi %*% grad)
      se <- sqrt(varLog)
      stat <- (tau_log - log(null)) / se
      p <- .p_from_stat(stat, alternative, df)

      zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)
      ci_lo <- exp(tau_log - zcrit * se)
      ci_hi <- exp(tau_log + zcrit * se)
    }

    return(list(
      method = "Wald-U (log-scale for ratios)",
      estimate = tau_hat, se = se, statistic = stat,
      df = if (is.null(df)) NA_real_ else df,
      p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
      se_scale = "log",
      details = list(pi = c(pi_win=pi_win, pi_loss=pi_loss, pi_tie=pi_tie),
                     Sigma_pi = Sigma_pi)
    ))
  }

  grad <- switch(estimand,
                 WD   = c(1, -1),
                 DOOR = 0.5 * c(1, -1))

  varTau <- as.numeric(t(grad) %*% Sigma_pi %*% grad)
  se <- sqrt(varTau)
  stat <- (tau_hat - null) / se
  p <- .p_from_stat(stat, alternative, df)

  zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)
  ci_lo <- tau_hat - zcrit * se
  ci_hi <- tau_hat + zcrit * se

  list(
    method = "Wald-U",
    estimate = tau_hat, se = se, statistic = stat,
    df = if (is.null(df)) NA_real_ else df,
    p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
    se_scale = "native",
    details = list(pi = c(pi_win=pi_win, pi_loss=pi_loss, pi_tie=pi_tie),
                   Sigma_pi = Sigma_pi)
  )
}

cw_wald_jk <- function(core, A, estimand, null, alternative, use_t, keep) {
  keep_mask <- rep(TRUE, length(core$N))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    if (any(is.na(m))) .stop("Unknown keep clusters: ", paste(keep[is.na(m)], collapse = ", "))
    keep_mask <- rep(FALSE, length(core$N)); keep_mask[m] <- TRUE
  }
  kept <- which(keep_mask)

  A0 <- A[kept]
  N0 <- as.integer(core$N[kept])
  U  <- core$Umat[kept, kept, drop = FALSE]
  Tm <- core$Tmat[kept, kept, drop = FALSE]

  M <- length(kept)
  if (M < 3) .stop("Need at least 3 kept clusters for wald_jk.")
  idx1 <- which(A0 == 1L)
  idx0 <- which(A0 == 0L)
  M1 <- length(idx1); M0 <- length(idx0)
  if (M1 < 1 || M0 < 1) .stop("Need at least 1 treated and 1 control cluster among kept.")

  n1 <- sum(N0[idx1]); n0 <- sum(N0[idx0])
  denom_tot <- n1 * n0
  if (denom_tot <= 0) .stop("No treated/control subjects after filtering.")

  WL_tot <- sum(U[idx1, idx0, drop = FALSE])
  T_tot  <- sum(Tm[idx1, idx0, drop = FALSE])
  tau_hat <- .tau_from_totals(WL_tot, T_tot, denom_tot, estimand)

  tau_lo <- rep(NA_real_, M)
  for (ii in seq_len(M)) {
    if (A0[ii] == 1L) {
      n1_i <- n1 - N0[ii]; n0_i <- n0
      denom_i <- n1_i * n0_i
      if (denom_i <= 0) next

      WL_i <- WL_tot - sum(U[ii, idx0, drop = TRUE])
      T_i  <- T_tot  - sum(Tm[ii, idx0, drop = TRUE])
      tau_lo[ii] <- .tau_from_totals(WL_i, T_i, denom_i, estimand)
    } else {
      n1_i <- n1; n0_i <- n0 - N0[ii]
      denom_i <- n1_i * n0_i
      if (denom_i <= 0) next

      WL_i <- WL_tot - sum(U[idx1, ii, drop = TRUE])
      T_i  <- T_tot  - sum(Tm[idx1, ii, drop = TRUE])
      tau_lo[ii] <- .tau_from_totals(WL_i, T_i, denom_i, estimand)
    }
  }

  df <- if (isTRUE(use_t)) (M - 1) else NULL
  zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)

  if (estimand %in% c("WR","WO")) {
    if (!is.finite(tau_hat) || tau_hat <= 0 || any(!is.finite(tau_lo)) || any(tau_lo <= 0)) {
      se <- stat <- p <- ci_lo <- ci_hi <- NA_real_
    } else {
      g_hat <- log(tau_hat)
      g_lo  <- log(tau_lo)

      v <- (M - 1) / M * sum((g_lo - mean(g_lo))^2)
      se <- sqrt(v)

      stat <- (g_hat - log(null)) / se
      p <- .p_from_stat(stat, alternative, df)

      ci_lo <- exp(g_hat - zcrit * se)
      ci_hi <- exp(g_hat + zcrit * se)
    }

    return(list(
      method = "Wald-JK (log-scale for ratios)",
      estimate = tau_hat, se = se, statistic = stat,
      df = if (is.null(df)) NA_real_ else df,
      p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
      se_scale = "log",
      details = list(tau_lo = tau_lo, M = M, M1 = M1, M0 = M0)
    ))
  }

  x <- tau_lo[is.finite(tau_lo)]
  if (length(x) < 2) {
    return(list(
      method = "Wald-JK",
      estimate = tau_hat, se = NA_real_, statistic = NA_real_,
      df = if (is.null(df)) NA_real_ else df,
      p_value = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
      se_scale = "native",
      details = list(message = "Insufficient finite leave-one-out estimates.", tau_lo = tau_lo)
    ))
  }

  v <- (M - 1) / M * sum((x - mean(x))^2)
  se <- sqrt(v)

  stat <- (tau_hat - null) / se
  p <- .p_from_stat(stat, alternative, df)

  ci_lo <- tau_hat - zcrit * se
  ci_hi <- tau_hat + zcrit * se

  list(
    method = "Wald-JK",
    estimate = tau_hat, se = se, statistic = stat,
    df = if (is.null(df)) NA_real_ else df,
    p_value = p, ci_lo = ci_lo, ci_hi = ci_hi,
    se_scale = "native",
    details = list(tau_lo = tau_lo, M = M, M1 = M1, M0 = M0)
  )
}

cw_perm <- function(core, A, estimand, null, alternative, B, seed, keep) {
  B <- as.integer(B)
  if (B < 1) .stop("For perm, B must be >= 1.")
  if (!is.null(seed)) set.seed(seed)

  keep_mask <- rep(TRUE, length(core$S))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    if (any(is.na(m))) .stop("Unknown keep clusters.")
    keep_mask <- rep(FALSE, length(core$S)); keep_mask[m] <- TRUE
  }
  kept <- which(keep_mask)

  obs <- cw_est(core, A, keep = keep)[[estimand]]
  M1 <- sum(A[kept] == 1L); M <- length(kept)
  if (M1 < 1 || M1 > (M - 1)) .stop("Need >=1 treated and >=1 control cluster among kept.")

  perm_vals <- numeric(B)
  for (b in seq_len(B)) {
    Aperm <- integer(length(A))
    Aperm[sample(kept, M1, replace = FALSE)] <- 1L
    perm_vals[b] <- cw_est(core, Aperm, keep = keep)[[estimand]]
  }

  p <- if (alternative == "two.sided") {
    (1 + sum(abs(perm_vals - null) >= abs(obs - null))) / (1 + B)
  } else if (alternative == "greater") {
    (1 + sum((perm_vals - null) >= (obs - null))) / (1 + B)
  } else {
    (1 + sum((perm_vals - null) <= (obs - null))) / (1 + B)
  }

  list(
    method = "Permutation (Fisher)",
    estimate = obs, se = NA_real_, statistic = NA_real_, df = NA_real_,
    p_value = p, ci_lo = NA_real_, ci_hi = NA_real_, se_scale = NA_character_,
    details = list(B = B, seed = seed, perm_vals = perm_vals)
  )
}

cw_fs <- function(core, A, estimand, null, alternative, use_t, B, seed, keep) {
  B <- as.integer(B)
  if (B < 0) .stop("For fs, B must be >= 0.")
  if (!is.null(seed)) set.seed(seed)

  S_all <- core$S
  N_all <- core$N
  Tmat  <- core$Tmat

  keep_mask <- rep(TRUE, length(S_all))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    if (any(is.na(m))) .stop("Unknown keep clusters.")
    keep_mask <- rep(FALSE, length(S_all)); keep_mask[m] <- TRUE
  }
  kept <- which(keep_mask)

  S <- as.numeric(S_all[kept])
  A0 <- as.integer(A[kept])
  N  <- as.integer(N_all[kept])

  M <- length(A0)
  M1 <- sum(A0 == 1L)
  if (M1 < 1 || M1 > (M - 1)) .stop("Need at least 1 treated and 1 control cluster among kept.")
  q <- M1 / M

  denom_score <- sqrt(q * (1 - q) * M / (M - 1) * sum(S^2))
  stat_score  <- sum((A0 - q) * S) / denom_score

  df <- if (isTRUE(use_t)) (M - 2) else NULL
  p_ref <- .p_from_stat(stat_score, alternative, df)

  p_perm <- NA_real_
  if (B > 0) {
    z_perm <- replicate(B, {
      Aperm <- integer(M); Aperm[sample.int(M, M1)] <- 1L
      sum((Aperm - q) * S) / denom_score
    })
    if (alternative == "two.sided") p_perm <- (1 + sum(abs(z_perm) >= abs(stat_score))) / (1 + B)
    if (alternative == "greater")   p_perm <- (1 + sum(z_perm >= stat_score)) / (1 + B)
    if (alternative == "less")      p_perm <- (1 + sum(z_perm <= stat_score)) / (1 + B)
  }

  idx1 <- which(A0 == 1L)
  idx0 <- which(A0 == 0L)
  n1 <- sum(N[idx1]); n0 <- sum(N[idx0])
  denom_pairs <- n1 * n0
  if (denom_pairs <= 0) .stop("No treated/control subjects after filtering.")

  WD_hat <- sum(S[idx1]) / denom_pairs
  T_hat  <- sum(Tmat[kept, kept, drop = FALSE][idx1, idx0, drop = FALSE])
  pi_tie_hat <- T_hat / denom_pairs

  a <- 1 - pi_tie_hat
  pi_win_hat  <- 0.5 * (a + WD_hat)
  pi_loss_hat <- 0.5 * (a - WD_hat)

  tau_hat <- switch(estimand,
                    WD   = WD_hat,
                    DOOR = 0.5 * (1 + WD_hat),
                    WO   = (1 + WD_hat) / (1 - WD_hat),
                    WR   = if (pi_win_hat > 0 && pi_loss_hat > 0) pi_win_hat / pi_loss_hat else NA_real_)

  se_WD <- denom_score / denom_pairs
  zcrit <- .crit_val(alpha = 0.05, alternative = alternative, df = df)

  if (estimand %in% c("WR","WO")) {
    if (!is.finite(tau_hat) || tau_hat <= 0) {
      se_tau <- stat_tau <- ci_lo <- ci_hi <- NA_real_
    } else {
      dlog <- if (estimand == "WO") .dlogWO_dWD(WD_hat) else .dlogWR_dWD(WD_hat, pi_tie_hat)
      se_tau <- abs(dlog) * se_WD
      stat_tau <- (log(tau_hat) - log(null)) / se_tau
      ci_lo <- exp(log(tau_hat) - zcrit * se_tau)
      ci_hi <- exp(log(tau_hat) + zcrit * se_tau)
    }

    return(list(
      method = "FS randomization",
      estimate = tau_hat, se = se_tau, statistic = stat_tau,
      df = if (is.null(df)) NA_real_ else df,
      p_value = if (B > 0) p_perm else p_ref,
      ci_lo = ci_lo, ci_hi = ci_hi,
      se_scale = "log",
      details = list(B = B, seed = seed, p_ref = p_ref, p_perm = p_perm, stat_score = stat_score)
    ))
  }

  if (estimand == "WD") {
    se_tau <- se_WD
  } else {
    se_tau <- 0.5 * se_WD
  }

  stat_tau <- (tau_hat - null) / se_tau
  ci_lo <- tau_hat - zcrit * se_tau
  ci_hi <- tau_hat + zcrit * se_tau

  list(
    method = "FS randomization",
    estimate = tau_hat, se = se_tau, statistic = stat_tau,
    df = if (is.null(df)) NA_real_ else df,
    p_value = if (B > 0) p_perm else p_ref,
    ci_lo = ci_lo, ci_hi = ci_hi,
    se_scale = "native",
    details = list(B = B, seed = seed, p_ref = p_ref, p_perm = p_perm, stat_score = stat_score)
  )
}

cw_jel <- function(core, A, estimand, null, keep) {
  keep_mask <- rep(TRUE, length(core$N))
  if (!is.null(keep)) {
    m <- match(as.character(keep), as.character(core$cluster_levels))
    if (any(is.na(m))) .stop("Unknown keep clusters.")
    keep_mask <- rep(FALSE, length(core$N)); keep_mask[m] <- TRUE
  }
  kept <- which(keep_mask)
  M <- length(kept)
  if (M < 3) .stop("Need at least 3 kept clusters for jel.")

  A0 <- A[kept]
  N0 <- as.integer(core$N[kept])
  U  <- core$Umat[kept, kept, drop = FALSE]
  Tm <- core$Tmat[kept, kept, drop = FALSE]

  idx1 <- which(A0 == 1L); idx0 <- which(A0 == 0L)
  if (length(idx1) < 1 || length(idx0) < 1) .stop("Need treated and control clusters among kept.")

  n1 <- sum(N0[idx1]); n0 <- sum(N0[idx0]); denom_tot <- n1 * n0
  if (denom_tot <= 0) .stop("No treated/control subjects after filtering.")

  WL_tot <- sum(U[idx1, idx0, drop = FALSE])
  T_tot  <- sum(Tm[idx1, idx0, drop = FALSE])

  tau_hat <- .tau_from_totals(WL_tot, T_tot, denom_tot, estimand)

  tau_lo <- rep(NA_real_, M)
  for (ii in seq_len(M)) {
    if (A0[ii] == 1L) {
      n1_i <- n1 - N0[ii]; n0_i <- n0; denom_i <- n1_i * n0_i
      if (denom_i <= 0) next
      WL_i <- WL_tot - sum(U[ii, idx0, drop = TRUE]); T_i <- T_tot - sum(Tm[ii, idx0, drop = TRUE])
      tau_lo[ii] <- .tau_from_totals(WL_i, T_i, denom_i, estimand)
    } else {
      n1_i <- n1; n0_i <- n0 - N0[ii]; denom_i <- n1_i * n0_i
      if (denom_i <= 0) next
      WL_i <- WL_tot - sum(U[idx1, ii, drop = TRUE]); T_i <- T_tot - sum(Tm[idx1, ii, drop = TRUE])
      tau_lo[ii] <- .tau_from_totals(WL_i, T_i, denom_i, estimand)
    }
  }

  if (any(!is.finite(tau_lo))) {
    return(list(
      method = "JEL (pooled)",
      estimate = tau_hat, se = NA_real_, statistic = NA_real_, df = NA_real_,
      p_value = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, se_scale = NA_character_,
      details = list(message = "Some leave-one-out estimates are not finite; JEL not computed.",
                     tau_lo = tau_lo)
    ))
  }

  use_log <- estimand %in% c("WR","WO")

  if (use_log) {
    if (!is.finite(tau_hat) || tau_hat <= 0 || any(tau_lo <= 0)) {
      return(list(
        method = "JEL (pooled; log-scale for ratios)",
        estimate = tau_hat, se = NA_real_, statistic = NA_real_, df = NA_real_,
        p_value = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, se_scale = "log",
        details = list(message = "tau_hat and all tau_lo must be > 0 for log-JEL.")
      ))
    }
    if (!is.finite(null) || null <= 0) .stop("For WR/WO log-JEL, null must be > 0.")

    g_hat <- log(tau_hat); g_lo <- log(tau_lo); null_g <- log(null)
    g_pseudo <- M * g_hat - (M - 1) * g_lo
    d <- g_pseudo - null_g
  } else {
    tau_pseudo <- M * tau_hat - (M - 1) * tau_lo
    d <- tau_pseudo - null
  }

  if (!any(d > 0) || !any(d < 0)) {
    return(list(
      method = if (use_log) "JEL (pooled; log-scale for ratios)" else "JEL (pooled)",
      estimate = tau_hat, se = NA_real_, statistic = Inf, df = 1, p_value = 0,
      ci_lo = NA_real_, ci_hi = NA_real_, se_scale = if (use_log) "log" else NA_character_,
      details = list(message = "JEL constraint infeasible.")
    ))
  }

  lo <- -1 / max(d[d > 0]) + 1e-12
  hi <- -1 / min(d[d < 0]) - 1e-12
  f <- function(lam) sum(d / (1 + lam * d))

  lam <- tryCatch(stats::uniroot(f, lower = lo, upper = hi)$root,
                  error = function(e) NA_real_)

  if (!is.finite(lam)) {
    return(list(
      method = if (use_log) "JEL (pooled; log-scale for ratios)" else "JEL (pooled)",
      estimate = tau_hat, se = NA_real_, statistic = NA_real_, df = NA_real_,
      p_value = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
      se_scale = if (use_log) "log" else NA_character_,
      details = list(message = "Failed to solve lambda in JEL.")
    ))
  }

  R <- 2 * sum(log(1 + lam * d))
  p <- 1 - stats::pchisq(R, df = 1)

  list(
    method = if (use_log) "JEL (pooled; log-scale for ratios)" else "JEL (pooled)",
    estimate = tau_hat, se = NA_real_, statistic = R, df = 1, p_value = p,
    ci_lo = NA_real_, ci_hi = NA_real_,
    se_scale = if (use_log) "log" else NA_character_,
    details = list(R = R, lambda = lam, d = d, tau_lo = tau_lo)
  )
}

# -------------------------
# Main single entry function
# -------------------------

#' WinsCRT: Win-statistics inference for CRT prioritized event logs
#'
#' @description
#' Computes one requested estimand and performs inference using one requested method.
#' Input must be longitudinal event-log data with cluster-level treatment.
#'
#' Status convention:
#'   - status = 0 means censor/no event
#'   - for positive statuses, larger value means higher priority
#'     (smaller value means lower priority)
#'
#' @param data data.frame in long event-log format.
#' @param cluster character: cluster id column.
#' @param subject character: subject id column.
#' @param trt character: treatment column (0/1), constant within cluster.
#' @param time character: event/censoring time column (numeric).
#' @param status character: status/priority column (integer >=0).
#' @param method one of "wald_score","wald_u","wald_jk","perm","fs","jel".
#' @param estimand one of "WD","WR","WO","DOOR".
#' @param null optional null value; default is canonical by estimand.
#' @param alternative "two.sided","greater","less" where applicable.
#' @param alpha confidence level is 1-alpha (default 0.05).
#' @param use_t logical; t-reference where implemented.
#' @param B integer; resamples for perm and optional fs randomization p-value.
#' @param seed optional integer seed.
#' @param keep optional vector of cluster IDs to include.
#' @param strict logical passed to C++ kernels.
#'
#' @return Object of class "WinsCRT".
#' @export
WinsCRT <- function(data,
                    cluster, subject, trt, time, status,
                    method = c("wald_score","wald_u","wald_jk","perm","fs","jel"),
                    estimand = c("WD","WR","WO","DOOR"),
                    null = NULL,
                    alternative = c("two.sided","greater","less"),
                    alpha = 0.05,
                    use_t = TRUE,
                    B = 2000L,
                    seed = NULL,
                    keep = NULL,
                    strict = TRUE) {

  method <- .match(method, c("wald_score","wald_u","wald_jk","perm","fs","jel"))
  estimand <- .match(estimand, c("WD","WR","WO","DOOR"))
  alternative <- .match(alternative, c("two.sided","greater","less"))

  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .stop("alpha must be in (0,1).")
  B <- as.integer(B)
  if (B < 0) .stop("B must be >=0.")

  data <- .validate_data(data, cluster, subject, trt, time, status)

  if (is.null(null)) null <- .null0(estimand)

  core <- NULL; core_tc <- NULL; A <- NULL

  if (method %in% c("wald_score","wald_jk","perm","fs","jel")) {
    core <- cw_core(data, cluster, subject, time, status, strict = strict)
    A <- cw_A(data, cluster, trt)
  }

  if (method %in% c("wald_u")) {
    data_u <- data
    if (!is.null(keep)) data_u <- data_u[data_u[[cluster]] %in% keep, , drop = FALSE]
    core_tc <- cw_core_tc(data_u, cluster, subject, trt, time, status, strict = strict)
  }

  res <- switch(method,
                wald_score = cw_wald_score(core, A, estimand, null, alternative, use_t, keep),
                wald_u     = cw_wald_u(core_tc, estimand, null, alternative, use_t),
                wald_jk    = cw_wald_jk(core, A, estimand, null, alternative, use_t, keep),
                perm       = cw_perm(core, A, estimand, null, alternative, B, seed, keep),
                fs         = cw_fs(core, A, estimand, null, alternative, use_t, B, seed, keep),
                jel        = cw_jel(core, A, estimand, null, keep))

  out <- list(
    call = match.call(),
    method_input = method,
    method = res$method,
    estimand = estimand,
    null = null,
    alternative = alternative,
    alpha = alpha,
    estimate = res$estimate,
    se = res$se,
    statistic = res$statistic,
    df = res$df,
    p_value = res$p_value,
    ci_lo = res$ci_lo,
    ci_hi = res$ci_hi,
    se_scale = res$se_scale,
    details = res$details
  )
  class(out) <- "WinsCRT"
  out
}

#' @export
print.WinsCRT <- function(x, digits = 6, ...) {
  cat("WinsCRT result\n")
  cat("Method    :", x$method, "\n")
  cat("Estimand  :", x$estimand, "\n")
  cat("Estimate  :", format(x$estimate, digits = digits), "\n")

  if (is.finite(x$se)) {
    sc <- if (!is.null(x$se_scale) && nzchar(x$se_scale)) paste0(" [", x$se_scale, " scale]") else ""
    cat("SE        :", format(x$se, digits = digits), sc, "\n", sep = "")
  } else {
    cat("SE        : NA\n")
  }

  if (is.finite(x$ci_lo) && is.finite(x$ci_hi)) {
    cat(sprintf("CI (%.1f%%): [%s, %s]\n",
                100 * (1 - x$alpha),
                format(x$ci_lo, digits = digits),
                format(x$ci_hi, digits = digits)))
  } else {
    cat("CI        : NA\n")
  }

  if (is.finite(x$statistic)) {
    if (is.finite(x$df)) {
      cat("Statistic :", format(x$statistic, digits = digits), " (df=", format(x$df, digits = digits), ")\n", sep = "")
    } else {
      cat("Statistic :", format(x$statistic, digits = digits), "\n")
    }
  } else {
    cat("Statistic : NA\n")
  }

  cat("p-value   :", format(x$p_value, digits = digits), "\n")
  invisible(x)
}

#' @export
summary.WinsCRT <- function(object, digits = 6, ...) {
  tab <- data.frame(
    Method = object$method,
    Estimand = object$estimand,
    Estimate = object$estimate,
    SE = object$se,
    SE_Scale = ifelse(is.null(object$se_scale), NA_character_, object$se_scale),
    CI_Lower = object$ci_lo,
    CI_Upper = object$ci_hi,
    Statistic = object$statistic,
    DF = object$df,
    P_Value = object$p_value,
    stringsAsFactors = FALSE
  )
  class(tab) <- c("summary.WinsCRT", class(tab))
  attr(tab, "digits") <- digits
  attr(tab, "alpha") <- object$alpha
  tab
}

#' @export
print.summary.WinsCRT <- function(x, ...) {
  digits <- attr(x, "digits")
  alpha <- attr(x, "alpha")
  cat(sprintf("Summary of WinsCRT (CI level: %.1f%%)\n\n", 100 * (1 - alpha)))
  num_cols <- c("Estimate", "SE", "CI_Lower", "CI_Upper", "Statistic", "DF", "P_Value")
  y <- x
  for (nm in num_cols) y[[nm]] <- ifelse(is.na(y[[nm]]), NA, signif(y[[nm]], digits))
  print.data.frame(y, row.names = FALSE, right = TRUE)
  invisible(x)
}
