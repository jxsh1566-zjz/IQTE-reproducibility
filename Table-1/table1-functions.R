# Functions for reproducing Table 1; companion entry point: table1-main.R.
# Sections: IQTE, IQTE-SC, RS, Deb, simulation/reporting, Excel export,
# then the saved loading, historical tuning coefficients, pilot supports and configurations.
# Sourcing this file only defines functions and constants; it runs no simulations.
# Numerical fits are recomputed from simulated data. Some coefficients from
# earlier tuning and the pilot outputs are retained for time and reproducibility.
# This does not fix the complete set of IQTE tuning parameters; BIC still runs.
# No external tuning, loading, support or spreadsheet template files are needed.
# Only the final Excel workbook is saved. See the final section for provenance.

# ---- IQTE: numerical core in a private environment ----
row1_make_iqte_engine <- local({
# Frozen IQTE numeric core; defining this factory never starts a simulation.
# Historical weighted IQTE implementation; the setting-specific c2 comes from config.
# c2 is a retained tuning multiplier, not the complete tuning specification.
# Each repetition selects lambda_c/gamma_c by the 40-candidate BIC search on
# group 1 and uses those multipliers with each group's sample-size scaling.
# Runtime dependencies: quantreg, Matrix, and osqp >= 1.0.0.
# No source file, pilot fit, or historical result outside this bundle is read.

#' Check the dimensions and support used by a quantile regression refit.
#' @param X,y Design matrix and response vector with matching sample sizes.
#' @param tau Quantile in (0,1).
#' @param supp Nonempty, distinct column indices, fewer than nrow(X).
#' @param x_new Loading vector of length ncol(X).
#' @return Invisibly TRUE; invalid input raises an informative error.
.check_refit <- function(X, y, tau, supp, x_new) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      length(y) != nrow(X) || any(!is.finite(y))) stop("Invalid X or y.")
  if (length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) stop("tau must be in (0,1).")
  if (!length(supp) || any(!is.finite(supp)) || any(supp != as.integer(supp)) ||
      anyDuplicated(supp) || any(supp < 1 | supp > ncol(X)) ||
      length(supp) >= nrow(X)) stop("supp must contain distinct valid columns, with length < n.")
  if (length(x_new) != ncol(X) || any(!is.finite(x_new))) stop("Invalid x_new.")
  invisible(TRUE)
}

#' Cache postselection fits, sparsity estimates and IQTE matrices.
#' @param X,y,tau,supp,x_new See .check_refit().
#' @param matrices Whether to compute H and Sigma; paired fits always use TRUE.
#' @return A cache shared directly by both paired objectives.
#' @details s_hat estimates reciprocal conditional density, using the original
#' absolute finite difference and bandwidth. No floor or ridge is introduced.
#' diagnostics records sign crossings before the absolute value and summaries
#' of s_hat; these diagnostics do not alter the estimates or score.
prepare_iqte <- function(X, y, tau, supp, x_new, matrices = TRUE) {
  .check_refit(X, y, tau, supp, x_new)
  n <- nrow(X)
  X_s <- X[, supp, drop = FALSE]
  refit <- quantreg::rq(y ~ X_s - 1, tau = tau, method = "fn")
  h <- min(tau * (1 - tau) / 2, n^(-1/6))
  lo <- quantreg::rq(y ~ X_s - 1, tau = tau - h, method = "fn")
  hi <- quantreg::rq(y ~ X_s - 1, tau = tau + h, method = "fn")
  beta <- as.numeric(stats::coef(refit))
  # Keep the original operation order to facilitate regression checks.
  Q_lo <- as.numeric(X_s %*% stats::coef(lo))
  Q_hi <- as.numeric(X_s %*% stats::coef(hi))
  s_hat <- abs(Q_hi - Q_lo) / (2 * h)
  raw_sparsity <- (Q_hi - Q_lo) / (2 * h)
  if (any(!is.finite(c(beta, s_hat)))) stop("Nonfinite quantile fit or sparsity estimate.")
  score <- s_hat * psi_tau(as.numeric(y - X_s %*% beta), tau)
  list(cache_id = new.env(parent = emptyenv()),
       X = X, y = y, n = n, tau = tau, supp = supp, x_new = x_new,
       X_s = X_s, beta = beta, s_hat = s_hat, h = h,
       init = as.numeric(crossprod(x_new[supp], beta)),
       S = as.numeric(crossprod(X, score)),
       diagnostics = list(crossing_rate = mean(raw_sparsity < 0),
                          nonpositive_rate = mean(raw_sparsity <= 0),
                          min_abs_eta = min(s_hat),
                          eta_quantiles = stats::quantile(s_hat, c(0, 0.01, 0.1, 0.5, 0.9, 0.99, 1),
                                                         names = TRUE)),
       H = if (matrices) crossprod(X, X * s_hat^2) / n else NULL,
       Sigma = if (matrices) crossprod(X) / n else NULL)
}

#' Validate a cache before reusing it on a sample.
#' @param prepared A result from prepare_iqte(); remaining arguments identify it.
#' @return Invisibly TRUE, or an error if the cache belongs to another fit.
.check_prepared <- function(prepared, X, y, tau, supp, x_new) {
  expected <- list(X = X, y = y, tau = tau, supp = supp, x_new = x_new)
  if (!all(vapply(names(expected), function(k) identical(prepared[[k]], expected[[k]]), logical(1)))) {
    stop("The prepared cache does not match this sample, support, tau or loading.")
  }
  invisible(TRUE)
}

#' Generate one group from the original heteroscedastic t(5) simulation.
#' @param n,p Sample size and dimension (p >= 11).
#' @param tau Quantile in (0,1); rho is the AR(1) correlation with abs(rho) < 1.
#' @param rho AR(1) correlation.
#' @param group Group 1 or 2; the noise multipliers are 4.5 and 1.
#' @param idx Columns used in the location component, originally 2:11.
#' @param x_new Numeric loading of length p.
#' @return List with X, y, beta_true, true_val and generation settings.
#' @details Draw order matches the original rowwise implementation.
make_data <- function(n, p, tau = 0.2, rho = 0.5,
                      group = c(1, 2), idx = 2:11, x_new = NULL) {
  if (length(n) != 1 || !is.finite(n) || n < 1 || n != as.integer(n) ||
      length(p) != 1 || !is.finite(p) || p < 11 || p != as.integer(p)) stop("Invalid n or p.")
  if (!is.finite(tau) || tau <= 0 || tau >= 1 || !is.finite(rho) || abs(rho) >= 1) stop("Invalid tau or rho.")
  if (length(x_new) != p || any(!is.finite(x_new))) stop("x_new must have length p.")
  if (any(!is.finite(idx)) || any(idx < 1 | idx > p) || any(idx != as.integer(idx))) stop("Invalid idx.")
  group <- match.arg(as.character(group), c("1","2"))
  group <- as.integer(group)
  
  gen_X_ar1 <- function(n, p, rho = 0.5) {
    X <- matrix(0, n, p)
    sd_eps <- sqrt(1 - rho^2)
    # Preserve the original rowwise RNG draw order, including unused e[1].
    draws <- matrix(rnorm(n * (p + 1L)), nrow = n, byrow = TRUE)
    X[, 1] <- draws[, p + 1L]
    for (j in 2:p) X[, j] <- rho * X[, j - 1L] + sd_eps * draws[, j]
    X
  }
  
  beta_list <- function(p, tau){
    b1 <- rep(0, p); b2 <- rep(0, p)
    b1[1] <- 4.5*qt(tau,5); b1[2] <- 1.2; b1[3] <- 1.125; b1[4] <- 1.6
    for(i in 1:7) b1[i+4] <- -1.6*i
    b2[1] <- 1*qt(tau,5); b2[2] <- 1.2; b2[3] <- 1.0; b2[4] <- 1.6
    for(i in 1:7) b2[i+4] <- 0.5*(i+5)
    list(b1 = b1, b2 = b2)
  }
  
  X <- gen_X_ar1(n, p, rho); X[, 1] <- abs(X[, 1])
  betas <- beta_list(p, tau)
  beta_true <- if (group == 1) betas$b1 else betas$b2
  y_lin <- as.vector(X[, idx, drop = FALSE] %*% beta_true[idx])
  a <- if (group == 1) 4.5 else 1.0
  eps <- rt(n,5)
  y <- y_lin + a * X[, 1] * eps
  
  true_val <- as.numeric(crossprod(x_new, beta_true))
  
  list(X = X, y = y, beta_true = beta_true, group = group, tau = tau, idx = idx,
       x_new = x_new, true_val = true_val)
}

# --- score ---
#' Evaluate the quantile score tau - 1(u <= 0).
#' @param u Numeric residuals; tau is the target quantile.
#' @param tau Quantile in (0,1).
#' @return Numeric score vector.
psi_tau <- function(u, tau) {
  tau - as.numeric(u <= 0)
}


# --- CI helper ---
#' Construct a normal confidence interval.
#' @param est,var Scalar estimate and estimated variance.
#' @param level Confidence level, default 0.95.
#' @return Numeric vector containing the lower and upper endpoints.
iqte_ci <- function(est, var, level = 0.95) {
  if (length(est) != 1 || !is.finite(est) || length(var) != 1 ||
      !is.finite(var) || var < 0) stop("CI requires a finite estimate and nonnegative variance.")
  if (length(level) != 1 || !is.finite(level) || level <= 0 || level >= 1) stop("level must be in (0,1).")
  z <- qnorm((1 + level) / 2)
  c(est - z * sqrt(var), est + z * sqrt(var))
}

# Fail at startup if the installed runtime cannot execute the native API.
# This function only checks dependencies; it never installs or upgrades them.
server_pair_check_dependencies <- function() {
  packages <- c("quantreg", "Matrix", "osqp")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(paste("Missing installed packages:", paste(missing, collapse = ", ")))
  if (utils::packageVersion("osqp") < "1.0.0") stop("Native warm reuse requires osqp >= 1.0.0.")
  invisible(vapply(packages, function(package) as.character(utils::packageVersion(package)), character(1)))
}

# Build the original p variable QP without a ridge or a change of coordinates.
# Only objective_gram differs between variants: H for weighted, Sigma for UW.
# A workspace belongs to one model in one call; none is returned for serialization.
.sp_problem <- function(objective_gram, prepared, c2) {
  X <- prepared$X; x <- prepared$x_new; Sigma <- prepared$Sigma
  p <- ncol(X); n <- nrow(X)
  normx <- sqrt(sum(x^2))
  workspace <- new.env(parent = emptyenv()); workspace$qp <- NULL
  list(P = Matrix::forceSymmetric(Matrix::Matrix(2 * objective_gram, sparse = TRUE)),
       A = Matrix::Matrix(rbind(Sigma, as.numeric(crossprod(x, Sigma)), X), sparse = TRUE),
       q = numeric(p), tau2 = c2 * normx^2 * sqrt(log(p) / n), normx = normx,
       Sigma = Sigma, X = X, x = x, workspace = workspace)
}

# Same settings, successful-status rule, operation order and primal checks as
# the frozen native implementation. A failed solve discards the workspace.
.sp_solve <- function(model, lambdak, gammak) {
  if (any(!is.finite(c(lambdak, gammak))) || min(lambdak, gammak) < 0) stop("Invalid tuning parameters.")
  workspace <- model$workspace; accepted <- FALSE
  on.exit(if (!accepted) workspace$qp <- NULL, add = TRUE)
  tau1 <- model$normx * lambdak; tau3 <- model$normx * gammak
  n <- nrow(model$X)
  lower <- c(model$x - tau1, model$normx^2 - model$tau2, rep(-tau3, n))
  upper <- c(model$x + tau1, model$normx^2 + model$tau2, rep(tau3, n))
  settings <- list(eps_abs = 1e-5, eps_rel = 1e-5, max_iter = 10000L,
                   verbose = FALSE, polishing = TRUE, warm_starting = TRUE)
  solver_reused <- !is.null(workspace$qp)
  if (!solver_reused) {
    qp <- osqp::osqp(P = model$P, q = model$q, A = model$A, l = lower, u = upper, pars = settings)
    workspace$qp <- qp
  } else {
    qp <- workspace$qp
    qp@Update(l = lower, u = upper)
  }
  raw <- qp@Solve()
  if (!identical(raw$info$status, "solved") || !length(raw$x) ||
      any(!is.finite(raw$x)) || !is.finite(raw$info$obj_val)) {
    stop(sprintf("OSQP did not return a finite optimal solution (status: %s).", raw$info$status))
  }
  M <- as.numeric(raw$x)
  if (length(M) != length(model$x)) stop("OSQP returned the wrong solution dimension.")
  sm <- as.numeric(model$Sigma %*% M)
  violations <- c(max(abs(sm - model$x)) - tau1,
                  abs(sum(model$x * sm) - model$normx^2) - model$tau2,
                  max(abs(model$X %*% M)) - tau3)
  limits <- 1e-3 * (1 + c(max(abs(model$x)) + tau1,
                          model$normx^2 + model$tau2, tau3))
  if (any(violations > limits)) stop("OSQP solution violates original IQTE constraints beyond tolerance.")
  accepted <- TRUE
  list(M_hat = M, value = raw$info$obj_val, status = "optimal", statistics = raw$info,
       constraint_violation = pmax(violations, 0), constraint_signed_excess = violations,
       constraint_tolerance = limits, lambda_k = lambdak, gamma_k = gammak,
       tau1 = tau1, tau2 = model$tau2, tau3 = tau3, solver_reused = solver_reused)
}

# The original BIC: log(M'H M) + log(n)/n * sum(abs(M) > .1).
# expand.grid order and strict '<' preserve the original tie handling.
# Successful group 1 reuses the winning vector; no 41st group 1 QP is solved.
# An all-failure result retains its complete grid for checkpoint diagnostics.
.sp_tune <- function(prepared, config, solve) {
  n <- prepared$n; p <- ncol(prepared$X)
  model <- .sp_problem(prepared$H, prepared, config$c2)
  grid <- expand.grid(lambda = config$lambda_grid, gamma = config$gamma_grid)
  grid$bic <- Inf; grid$A <- NA_real_; grid$df_M <- NA_integer_
  grid$status <- "not_run"; grid$error <- ""; grid$elapsed_sec <- NA_real_
  grid$solver_reused <- FALSE; grid$iterations <- NA_integer_; grid$rho_updates <- NA_integer_
  best <- NULL; best_j <- NA_integer_; best_bic <- Inf
  for (j in seq_len(nrow(grid))) {
    started <- proc.time()[["elapsed"]]
    sol <- tryCatch(solve(model, grid$lambda[j] * sqrt(log(p) / n),
                         grid$gamma[j] * sqrt(log(p)), "weighted_bic", 1L), error = identity)
    grid$elapsed_sec[j] <- proc.time()[["elapsed"]] - started
    if (inherits(sol, "error")) {
      grid$status[j] <- "failed"; grid$error[j] <- conditionMessage(sol)
      next
    }
    M <- sol$M_hat
    grid$solver_reused[j] <- sol$solver_reused
    grid$iterations[j] <- sol$statistics$iter
    grid$rho_updates[j] <- sol$statistics$rho_updates
    A <- as.numeric(t(M) %*% prepared$H %*% M)
    grid$A[j] <- A; grid$status[j] <- sol$status
    if (!is.finite(A) || A <= 0) {
      model$workspace$qp <- NULL
      grid$status[j] <- "invalid_objective"; grid$error[j] <- "BIC requires a positive finite objective."
      next
    }
    grid$df_M[j] <- sum(abs(M) > 0.1)
    grid$bic[j] <- log(A) + log(n) / n * grid$df_M[j]
    if (grid$bic[j] < best_bic) {
      best <- sol; best_j <- j; best_bic <- grid$bic[j]
    }
  }
  list(grid = grid, solution = best, selected_index = best_j,
       lambda_c = if (is.null(best)) NA_real_ else grid$lambda[best_j],
       gamma_c = if (is.null(best)) NA_real_ else grid$gamma[best_j],
       error = if (is.null(best)) paste("All BIC candidates failed.", paste(unique(grid$error), collapse = "; ")) else "")
}

# Both variants use precisely the same prepared score and H in inference.
# The objective value alone changes with the optimization Gram matrix.
.sp_infer <- function(prepared, solution, lambda_c, gamma_c, variant) {
  n <- prepared$n; p <- ncol(prepared$X); M <- solution$M_hat
  expected <- c(lambda_c * sqrt(log(p) / n), gamma_c * sqrt(log(p)))
  if (!isTRUE(all.equal(c(solution$lambda_k, solution$gamma_k), expected))) stop("Selected tuning mismatch.")
  estimate <- prepared$init + as.numeric(crossprod(M, prepared$S)) / n
  variance <- prepared$tau * (1 - prepared$tau) / n * as.numeric(t(M) %*% prepared$H %*% M)
  ci <- iqte_ci(estimate, variance)
  h_objective <- as.numeric(crossprod(M, prepared$H %*% M))
  sigma_objective <- as.numeric(crossprod(M, prepared$Sigma %*% M))
  expected_objective <- if (variant == "weighted") h_objective else sigma_objective
  objective_matches <- isTRUE(all.equal(solution$value, expected_objective, tolerance = 1e-10))
  if (variant == "unweighted" && !objective_matches) stop("UW objective does not match M' Sigma M.")
  list(ok = TRUE, error = "", estimate = estimate, variance = variance, init = prepared$init,
       ci = ci, M_hat = M, XM = as.numeric(prepared$X %*% M),
       weighted_objective = h_objective, unweighted_objective = sigma_objective,
       solver_objective = solution$value, solver_objective_matches = objective_matches,
       actual_lambda = solution$lambda_k, actual_gamma = solution$gamma_k,
       lambda_c = lambda_c, gamma_c = gamma_c, status = solution$status,
       solver_statistics = solution$statistics, solver_reused = solution$solver_reused,
       constraint_violation = solution$constraint_violation,
       constraint_signed_excess = solution$constraint_signed_excess,
       constraint_tolerance = solution$constraint_tolerance,
       constraints_within_frozen_tolerance = all(solution$constraint_signed_excess <= solution$constraint_tolerance),
       tau1 = solution$tau1, tau2 = solution$tau2, tau3 = solution$tau3,
       variance_formula = prepared$tau * (1 - prepared$tau) / n * h_objective,
       variance_uses_H = TRUE, estimate_uses_original_score = TRUE,
       shared_prepared = TRUE)
}

.sp_signature <- function(dat) {
  c(nrow = nrow(dat$X), ncol = ncol(dat$X), sumX = sum(dat$X), sumX2 = sum(dat$X^2),
    sumY = sum(dat$y), sumY2 = sum(dat$y^2), firstX = dat$X[1L, 1L],
    lastX = dat$X[nrow(dat$X), ncol(dat$X)], firstY = dat$y[1L])
}

.sp_row <- function(rep_id, data_seed, method_seed, variant) {
  data.frame(rep_id = rep_id, data_seed = data_seed, method_seed = method_seed,
    variant = variant, ok = FALSE, estimate = NA_real_, variance = NA_real_, se = NA_real_,
    ci_low = NA_real_, ci_high = NA_real_, true_delta = NA_real_, covered = NA,
    length = NA_real_, bias = NA_real_, error = "", warnings = "", method_seconds = 0,
    lambda_c = NA_real_, gamma_c = NA_real_, variance1 = NA_real_, variance2 = NA_real_,
    estimate1 = NA_real_, estimate2 = NA_real_, init1 = NA_real_, init2 = NA_real_,
    actual_lambda1 = NA_real_, actual_lambda2 = NA_real_, actual_gamma = NA_real_,
    selected_constraint_violation = NA_real_, qp_attempts = 0L, fit_calls = 0L,
    weighted_qp_attempts = 0L, unweighted_qp_attempts = 0L,
    weighted_bic_qp_attempts = 0L, weighted_selected_qp_attempts = 0L,
    unweighted_group1_qp_attempts = 0L, unweighted_group2_qp_attempts = 0L,
    tuning_total = 0L, tuning_failed = 0L, shared_prepared = TRUE,
    stringsAsFactors = FALSE)
}

.sp_complete_row <- function(row, groups) {
  for (k in 1:2) {
    group <- groups[[k]]
    if (isTRUE(group$ok)) {
      row[[paste0("variance", k)]] <- group$variance
      row[[paste0("estimate", k)]] <- group$estimate
      row[[paste0("init", k)]] <- group$init
    }
  }
  ok <- vapply(groups, function(group) isTRUE(group$ok), logical(1))
  if (all(ok)) {
    estimate <- groups[[1L]]$estimate - groups[[2L]]$estimate
    variance <- groups[[1L]]$variance + groups[[2L]]$variance
    if (is.finite(estimate) && is.finite(variance) && variance > 0) {
      ci <- iqte_ci(estimate, variance)
      row$ok <- TRUE; row$estimate <- estimate; row$variance <- variance
      row$se <- sqrt(variance); row$ci_low <- ci[1L]; row$ci_high <- ci[2L]
      row$covered <- row$true_delta >= ci[1L] && row$true_delta <= ci[2L]
      row$length <- diff(ci); row$bias <- estimate - row$true_delta
      row$selected_constraint_violation <- max(unlist(lapply(groups, `[[`, "constraint_violation")))
    } else row$error <- "Combined estimate or variance is invalid."
  } else {
    row$error <- paste(vapply(which(!ok), function(k)
      paste0("group ", k, ": ", groups[[k]]$error), character(1)), collapse = " | ")
  }
  row
}

#' Construct the historical Table 1 IQTE engine for a frozen input configuration.
#' @param config Returned by table1_configs(); preserves loading, pilot support,
#' tuning grids and independent data/method seed bases from the earlier run.
#' @return A list with run(rep_id), config and method. Each run returns one row.
#' @details BIC is evaluated over all 40 candidates in the original order. The
#' winning group 1 vector is reused, and group 2 uses the selected multipliers.
#' Only weighted IQTE is run; the former paired unweighted solves are omitted.
#' The matrix model, native OSQP tolerances and warm reuse are unchanged.
  function(config) {
    required <- c("n", "p", "tau", "rho", "idx", "x_new", "support", "lambda_grid",
                  "gamma_grid", "c2", "data_seed_base", "method_seed_base", "rng_kind")
    if (!is.list(config) || !all(required %in% names(config))) stop("Incomplete IQTE configuration.")
    table1_validate_config(config)
    run <- function(rep_id) {
      started <- proc.time()[["elapsed"]]
      if (length(rep_id) != 1L || !is.finite(rep_id) || rep_id < 1 || rep_id != as.integer(rep_id))
        stop("rep_id must be a positive integer.")
      data_seed <- config$data_seed_base + rep_id
      method_seed <- config$method_seed_base + rep_id
      if (any(!is.finite(c(data_seed, method_seed))) || min(data_seed, method_seed) < 0 ||
          max(data_seed, method_seed) > .Machine$integer.max ||
          any(c(data_seed, method_seed) != as.integer(c(data_seed, method_seed)))) stop("Invalid IQTE seeds.")
      row <- .sp_row(rep_id, data_seed, method_seed, "weighted")
      if (length(config$true_delta) == 1L) row$true_delta <- config$true_delta
      failed <- function(message) list(ok = FALSE, error = message)
      groups <- list(failed("Not started."), failed("Not started."))
      warning_messages <- character(); tuning <- NULL; attempts <- list()
      solve <- function(model, lambda, gamma, stage, group) {
        at <- proc.time()[["elapsed"]]
        result <- tryCatch(.sp_solve(model, lambda, gamma), error = identity)
        good <- !inherits(result, "error")
        attempts[[length(attempts) + 1L]] <<- data.frame(stage = stage, group = group,
          ok = good, status = if (good) result$status else "failed",
          elapsed_seconds = proc.time()[["elapsed"]] - at,
          solver_reused = if (good) result$solver_reused else NA,
          constraint_violation = if (good) max(result$constraint_violation) else NA_real_,
          error = if (good) "" else conditionMessage(result), stringsAsFactors = FALSE)
        if (!good) stop(result)
        result
      }
      outcome <- tryCatch(withCallingHandlers({
        server_pair_check_dependencies()
        do.call(RNGkind, as.list(config$rng_kind))
        set.seed(data_seed)
        dat <- list(make_data(config$n[1L], config$p, config$tau, config$rho, 1L, config$idx, config$x_new),
                    make_data(config$n[2L], config$p, config$tau, config$rho, 2L, config$idx, config$x_new))
        row$true_delta <- dat[[1L]]$true_val - dat[[2L]]$true_val
        set.seed(method_seed)
        prepared1 <- prepare_iqte(dat[[1L]]$X, dat[[1L]]$y, config$tau, config$support, config$x_new)
        .check_prepared(prepared1, dat[[1L]]$X, dat[[1L]]$y, config$tau, config$support, config$x_new)
        tuning <- .sp_tune(prepared1, config, solve)
        if (is.null(tuning$solution)) stop(tuning$error)
        row$lambda_c <- tuning$lambda_c; row$gamma_c <- tuning$gamma_c
        row$actual_lambda1 <- tuning$lambda_c * sqrt(log(config$p) / config$n[1L])
        row$actual_lambda2 <- tuning$lambda_c * sqrt(log(config$p) / config$n[2L])
        row$actual_gamma <- tuning$gamma_c * sqrt(log(config$p))
        groups[[1L]] <- tryCatch(.sp_infer(prepared1, tuning$solution,
          tuning$lambda_c, tuning$gamma_c, "weighted"), error = function(e) failed(conditionMessage(e)))
        prepared2 <- tryCatch(prepare_iqte(dat[[2L]]$X, dat[[2L]]$y, config$tau, config$support, config$x_new),
                              error = identity)
        groups[[2L]] <- tryCatch({
          if (inherits(prepared2, "error")) stop(prepared2)
          .check_prepared(prepared2, dat[[2L]]$X, dat[[2L]]$y, config$tau, config$support, config$x_new)
          model <- .sp_problem(prepared2$H, prepared2, config$c2)
          solution <- solve(model, row$actual_lambda2, row$actual_gamma, "weighted_selected", 2L)
          .sp_infer(prepared2, solution, tuning$lambda_c, tuning$gamma_c, "weighted")
        }, error = function(e) failed(conditionMessage(e)))
        TRUE
      }, warning = function(w) {
        warning_messages <<- c(warning_messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
      if (inherits(outcome, "error")) {
        for (k in 1:2) if (!isTRUE(groups[[k]]$ok)) groups[[k]] <- failed(conditionMessage(outcome))
      }
      row <- .sp_complete_row(row, groups)
      result <- data.frame(method = "IQTE", rep_id = as.integer(rep_id), data_seed = as.integer(data_seed),
        method_seed = as.integer(method_seed), ok = row$ok, estimate = row$estimate, se = row$se,
        true_delta = row$true_delta, covered = row$covered, length = row$length,
        reject_positive = if (isTRUE(row$ok)) row$estimate - stats::qnorm(.95) * row$se > 0 else NA,
        elapsed_seconds = proc.time()[["elapsed"]] - started, error = row$error,
        ci_lower = row$ci_low, ci_upper = row$ci_high, bias = row$bias,
        variance = row$variance, warnings = paste(unique(warning_messages), collapse = " | "),
        lambda_c = row$lambda_c, gamma_c = row$gamma_c,
        actual_lambda1 = row$actual_lambda1, actual_lambda2 = row$actual_lambda2,
        actual_gamma = row$actual_gamma, c2 = config$c2,
        selected_constraint_violation = row$selected_constraint_violation,
        qp_attempts = length(attempts),
        tuning_total = if (is.null(tuning)) 0L else nrow(tuning$grid),
        tuning_failed = if (is.null(tuning)) NA_integer_ else sum(!is.finite(tuning$grid$bic)),
        stringsAsFactors = FALSE)
      attr(result, "iqte_tuning") <- if (is.null(tuning)) NULL else tuning$grid
      attr(result, "iqte_qp_attempts") <- if (length(attempts)) do.call(rbind, attempts) else data.frame()
      result
    }
    list(method = "IQTE", run = run, config = config)
  }
})

# ---- IQTE-SC: unchanged verified numerical core in a private environment ----
# The final package contains this code inline in table1-functions.R; no source() calls
# or external method scripts are required. Historical inputs are embedded in table1_configs().
row1_make_sc_engine <- local({
# Standalone IQTE-SC numerical core. Sourcing never starts a simulation.
# Historical SC tuning, analytic zero branch, and native OSQP for nonzero directions.
# Dependencies: quantreg, Matrix, osqp >= 1.0.0. Only OSQP is used.
# Source functions.R MD5: be956eeee732ccbb2d59f0883dfeba68

#' Run an existing CVXR problem with OSQP and validate its solution.
#' @param problem A CVXR Problem; variable is its decision variable.
#' @param variable CVXR Variable whose numeric value is returned.
#' @param solver Must be "OSQP". No fallback solver is used.
#' @return Status, objective, numeric solution and solver statistics.
.solve_osqp <- function(problem, variable, solver = "OSQP") {
  if (!identical(toupper(solver), "OSQP")) stop("This study requires solver = 'OSQP'.")
  if ("psolve" %in% getNamespaceExports("CVXR")) {
    objective <- CVXR::psolve(problem, solver = "OSQP", warm_start = FALSE)
    result <- list(status = CVXR::status(problem), solver = "OSQP",
                   value = as.numeric(objective),
                   solution = as.numeric(CVXR::value(variable)),
                   statistics = CVXR::solver_stats(problem))
  } else {
    # Compatibility with the CVXR version used by the original scripts.
    old <- getExportedValue("CVXR", "solve")(problem, solver = "OSQP",
                                            warm_start = FALSE)
    result <- list(status = old$status, solver = "OSQP", value = old$value,
                   solution = as.numeric(old$getValue(variable)), statistics = NULL)
  }
  if (!identical(result$status, "optimal") || !length(result$solution) ||
      any(!is.finite(result$solution)) || !is.finite(result$value)) {
    stop(sprintf("OSQP did not return a finite optimal solution (status: %s).",
                 result$status))
  }
  result
}

#' Check the dimensions and support used by a quantile regression refit.
#' @param X,y Design matrix and response vector with matching sample sizes.
#' @param tau Quantile in (0,1).
#' @param supp Nonempty, distinct column indices, fewer than nrow(X).
#' @param x_new Loading vector of length ncol(X).
#' @return Invisibly TRUE; invalid input raises an informative error.
.check_refit <- function(X, y, tau, supp, x_new) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      length(y) != nrow(X) || any(!is.finite(y))) stop("Invalid X or y.")
  if (length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) stop("tau must be in (0,1).")
  if (!length(supp) || any(!is.finite(supp)) || any(supp != as.integer(supp)) ||
      anyDuplicated(supp) || any(supp < 1 | supp > ncol(X)) ||
      length(supp) >= nrow(X)) stop("supp must contain distinct valid columns, with length < n.")
  if (length(x_new) != ncol(X) || any(!is.finite(x_new))) stop("Invalid x_new.")
  invisible(TRUE)
}

#' Generate one group in the heteroscedastic t(5) simulation (Section 4.1).
#' @param n,p Sample size and dimension (p >= 11).
#' @param tau Quantile in (0,1); rho is the AR(1) correlation with abs(rho) < 1.
#' @param rho AR(1) correlation.
#' @param group Group 1 or 2; the noise multipliers are 4.5 and 1.
#' @param idx Columns used in the location component, originally 2:11.
#' @param x_new Numeric loading of length p.
#' @return List with X, y, beta_true, true_val and generation settings.
#' @details Draw order matches the original rowwise implementation.
make_data <- function(n, p, tau = 0.8, rho = 0.5,
                      group = c(1, 2), idx = 2:11, x_new = NULL) {
  if (length(n) != 1 || !is.finite(n) || n < 1 || n != as.integer(n) ||
      length(p) != 1 || !is.finite(p) || p < 11 || p != as.integer(p)) stop("Invalid n or p.")
  if (!is.finite(tau) || tau <= 0 || tau >= 1 || !is.finite(rho) || abs(rho) >= 1) stop("Invalid tau or rho.")
  if (length(x_new) != p || any(!is.finite(x_new))) stop("x_new must have length p.")
  if (any(!is.finite(idx)) || any(idx < 1 | idx > p) || any(idx != as.integer(idx))) stop("Invalid idx.")
  group <- match.arg(as.character(group), c("1","2"))
  group <- as.integer(group)
  
  gen_X_ar1 <- function(n, p, rho = 0.5) {
    X <- matrix(0, n, p)
    sd_eps <- sqrt(1 - rho^2)
    # Preserve the original rowwise RNG draw order, including unused e[1].
    draws <- matrix(rnorm(n * (p + 1L)), nrow = n, byrow = TRUE)
    X[, 1] <- draws[, p + 1L]
    for (j in 2:p) X[, j] <- rho * X[, j - 1L] + sd_eps * draws[, j]
    X
  }
  
  beta_list <- function(p, tau){
    b1 <- rep(0, p); b2 <- rep(0, p)
    b1[1] <- 4.5*qt(tau,5); b1[2] <- 1.2; b1[3] <- 1.125; b1[4] <- 1.6
    for(i in 1:7) b1[i+4] <- -1.6*i
    b2[1] <- 1*qt(tau,5); b2[2] <- 1.2; b2[3] <- 1.0; b2[4] <- 1.6
    for(i in 1:7) b2[i+4] <- 0.5*(i+5)
    list(b1 = b1, b2 = b2)
  }
  
  X <- gen_X_ar1(n, p, rho); X[, 1] <- abs(X[, 1])
  betas <- beta_list(p, tau)
  beta_true <- if (group == 1) betas$b1 else betas$b2
  y_lin <- as.vector(X[, idx, drop = FALSE] %*% beta_true[idx])
  a <- if (group == 1) 4.5 else 1.0
  eps <- rt(n,5)
  y <- y_lin + a * X[, 1] * eps
  
  true_val <- as.numeric(crossprod(x_new, beta_true))
  
  list(X = X, y = y, beta_true = beta_true, group = group, tau = tau, idx = idx,
       x_new = x_new, true_val = true_val)
}

# --- score ---
#' Evaluate the quantile score tau - 1(u <= 0).
#' @param u Numeric residuals; tau is the target quantile.
#' @param tau Quantile in (0,1).
#' @return Numeric score vector.
psi_tau <- function(u, tau) {
  tau - as.numeric(u <= 0)
}

# --- CI helper ---
#' Construct a normal confidence interval.
#' @param est,var Scalar estimate and estimated variance.
#' @param level Confidence level, default 0.95.
#' @return Numeric vector containing the lower and upper endpoints.
iqte_ci <- function(est, var, level = 0.95) {
  if (length(est) != 1 || !is.finite(est) || length(var) != 1 ||
      !is.finite(var) || var < 0) stop("CI requires a finite estimate and nonnegative variance.")
  if (length(level) != 1 || !is.finite(level) || level <= 0 || level >= 1) stop("level must be in (0,1).")
  z <- qnorm((1 + level) / 2)
  c(est - z * sqrt(var), est + z * sqrt(var))
}

#' Solve the IQTE-SC projection with only the coordinate constraint.
#' @param H,Sigma Weighted and unweighted Gram matrices.
#' @param x,lambdak Loading and theoretical tuning parameter.
#' @param eps Ridge constant, default zero.
#' @param solver Must be OSQP; backend selects native bounds or the CVXR reference.
#' @return Status, objective, M_hat and original constraint violation.
#' @details Both backends solve the same p dimensional QP. No ridge, extra
#' constraint or replacement solver is introduced by the native backend.
deb_IQTE_proj_only <- function(H, Sigma, x, lambdak,
                               eps = 0, solver = "OSQP", backend = c("native", "cvxr")) {
  backend <- match.arg(backend)
  if (!identical(toupper(solver), "OSQP")) stop("This study requires solver = 'OSQP'.")
  p <- length(x)
  if (!is.matrix(H))     H     <- as.matrix(H)
  if (!is.matrix(Sigma)) Sigma <- as.matrix(Sigma)
  if (!p || !identical(dim(H), c(p, p)) || !identical(dim(Sigma), c(p, p)) ||
      any(!is.finite(c(H, Sigma, x, lambdak, eps))) || length(lambdak) != 1L ||
      length(eps) != 1L || lambdak < 0 || eps < 0) stop("Invalid SC projection inputs.")
  
  normx <- sqrt(sum(x^2))
  tau1  <- normx * lambdak
  
  H_eps <- if (eps == 0) H else H + diag(eps, p)
  if (backend == "native") {
    if (utils::packageVersion("osqp") < "1.0.0") stop("Native SC requires osqp >= 1.0.0.")
    qp <- osqp::osqp(P = Matrix::forceSymmetric(Matrix::Matrix(2 * H_eps, sparse = TRUE)),
      q = numeric(p), A = Matrix::Matrix(Sigma, sparse = TRUE), l = x - tau1, u = x + tau1,
      pars = list(eps_abs = 1e-5, eps_rel = 1e-5, max_iter = 10000L,
                  polishing = TRUE, verbose = FALSE))
    raw <- qp@Solve()
    if (!identical(raw$info$status, "solved") || length(raw$x) != p ||
        any(!is.finite(raw$x)) || !is.finite(raw$info$obj_val))
      stop(sprintf("OSQP did not solve the SC projection (status: %s).", raw$info$status))
    res <- list(status = "optimal", value = raw$info$obj_val,
                solution = as.numeric(raw$x), statistics = raw$info)
  } else {
    M <- CVXR::Variable(p)
    prob <- CVXR::Problem(CVXR::Minimize(CVXR::quad_form(M, H_eps)),
      list(Sigma %*% M - x <= tau1, -(Sigma %*% M - x) <= tau1))
    res <- .solve_osqp(prob, M, solver)
  }
  M_hat <- res$solution
  violation <- max(0, max(abs(as.numeric(Sigma %*% M_hat) - x)) - tau1)
  if (violation > 1e-3 * (1 + max(abs(x)) + tau1))
    stop("SC solution violates its original constraint beyond tolerance.")
  
  list(
    status = res$status,
    value  = res$value,
    M_hat  = M_hat,
    constraint_violation = violation,
    statistics = res$statistics,
    backend = backend
  )
}

#' Fit the three support restricted quantile regressions needed by IQTE-SC.
#' @param X,y,tau,supp,x_new Validated sample, quantile, support and loading.
#' @return Support design, coefficients, sparsity, initial estimate and diagnostics.
#' @details rq.fit.fnb is the numerical routine used by rq(method="fn").
#' This path avoids formula construction and full dimensional scores/matrices
#' that the analytic zero branch does not use. Bandwidth and absolute finite
#' differences are unchanged; no density floor is imposed.
.prepare_sc <- function(X, y, tau, supp, x_new) {
  n <- nrow(X); X_s <- X[, supp, drop = FALSE]
  h <- min(tau * (1 - tau) / 2, n^(-1/6))
  beta <- as.numeric(quantreg::rq.fit.fnb(X_s, y, tau = tau)$coefficients)
  lo <- quantreg::rq.fit.fnb(X_s, y, tau = tau - h)$coefficients
  hi <- quantreg::rq.fit.fnb(X_s, y, tau = tau + h)$coefficients
  raw_sparsity <- (as.numeric(X_s %*% hi) - as.numeric(X_s %*% lo)) / (2 * h)
  s_hat <- abs(raw_sparsity)
  if (any(!is.finite(c(beta, s_hat)))) stop("Nonfinite SC fit or sparsity estimate.")
  list(X_s = X_s, beta = beta, s_hat = s_hat, h = h,
       init = as.numeric(crossprod(x_new[supp], beta)),
       diagnostics = list(crossing_rate = mean(raw_sparsity < 0),
         nonpositive_rate = mean(raw_sparsity <= 0), min_abs_eta = min(s_hat),
         eta_quantiles = stats::quantile(s_hat, c(0, .01, .1, .5, .9, .99, 1))))
}

#' Compute IQTE-SC, including the zero-projection sandwich rule in Section 4.2.
#' @param X,y,n,tau,supp,x_new Sample, sample size, quantile, support and loading.
#' @param lambda_c Multiplier of sqrt(log(p)/n).
#' @param M_tol Retained for call compatibility; zero feasibility is now checked exactly.
#' @param verbose Whether to print a summary; solver must be OSQP.
#' @param solver Must be OSQP for nonzero projection problems; backend selects its API.
#' @return est, var, se, ci, method flag, projection and zero-feasibility indicator.
#' @details A feasible zero vector is an exact global minimizer, so no numerical
#' optimization is needed in that case. Solver errors never trigger sandwich.
fit_one_proj_sandwich <- function(X, y, n, tau, supp, x_new,
                                  lambda_c = 1.0, M_tol = 1e-6,
                                  verbose = TRUE, solver = "OSQP", backend = c("native", "cvxr")) {
  started <- proc.time()[["elapsed"]]
  backend <- match.arg(backend)
  .check_refit(X, y, tau, supp, x_new)
  if (n != nrow(X)) stop("n must equal nrow(X).")
  if (!identical(toupper(solver), "OSQP")) stop("This study requires solver = 'OSQP'.")
  if (length(lambda_c) != 1 || !is.finite(lambda_c) || lambda_c < 0) stop("Invalid lambda_c.")
  p <- ncol(X)
  lambdak <- lambda_c * sqrt(log(p) / n)
  # M=0 is an exact global minimizer of this PSD QP whenever it is feasible.
  zero_feasible <- max(abs(x_new)) <= sqrt(sum(x_new^2)) * lambdak
  prepared <- .prepare_sc(X, y, tau, supp, x_new)
  prepared_seconds <- proc.time()[["elapsed"]] - started
  qp_started <- proc.time()[["elapsed"]]; violation <- 0
  if (zero_feasible) {
    M <- numeric(p); use_proj <- FALSE; status <- "analytic_zero"
  } else {
    H <- crossprod(X, X * prepared$s_hat^2) / n
    Sigma <- crossprod(X) / n
    sol <- deb_IQTE_proj_only(H, Sigma, x_new, lambdak, eps = 0, solver = solver, backend = backend)
    M <- sol$M_hat; status <- sol$status
    violation <- sol$constraint_violation
    # Numerical failure is an error, never a reason to use the sandwich branch.
    if (length(M) != p || any(!is.finite(M))) stop("Invalid SC projection.")
    use_proj <- TRUE
  }
  projection_seconds <- proc.time()[["elapsed"]] - qp_started
  if (use_proj) {
    z <- as.numeric(X %*% M)
    score <- prepared$s_hat * psi_tau(as.numeric(y - prepared$X_s %*% prepared$beta), tau)
    estimate <- prepared$init + sum(z * score) / n
    variance <- tau * (1 - tau) * sum((z * prepared$s_hat)^2) / n^2
    method <- "projection"
  } else {
    if (any(prepared$s_hat <= 0)) stop("Sandwich variance requires strictly positive sparsity estimates.")
    X_s <- prepared$X_s
    J <- crossprod(X_s, X_s / prepared$s_hat) / n
    J_inv_x <- solve(J, x_new[supp])
    variance <- tau * (1 - tau) * sum(as.numeric(X_s %*% J_inv_x)^2) / n^2
    estimate <- prepared$init; method <- "sandwich"
  }
  ci <- iqte_ci(estimate, variance)
  if (verbose) cat(sprintf("  method=%s  init=%.4f  est=%.4f  se=%.4f\n",
                           method, prepared$init, estimate, sqrt(variance)))
  list(est = estimate, var = variance, se = sqrt(variance), ci = ci,
       init = prepared$init, method = method, M_hat = M, use_proj = use_proj,
       status = status, zero_feasible = zero_feasible,
       lambda_k = lambdak, constraint_bound = sqrt(sum(x_new^2)) * lambdak,
       constraint_violation = violation, qp_count = as.integer(use_proj),
       diagnostics = prepared$diagnostics, backend = if (use_proj) backend else "analytic",
       timing = c(prepare = prepared_seconds, projection = projection_seconds,
                  total = proc.time()[["elapsed"]] - started))
}

#' Combine two independent IQTE-SC estimates and variances.
#' @param X1,y1,X2,y2 Samples from the two groups.
#' @param tau,supp,x_new Shared quantile, support and loading.
#' @param lambda_c Projection tuning constant.
#' @param verbose Whether to print group summaries; solver must be OSQP.
#' @param solver Must be OSQP; backend chooses native or reference CVXR interface.
#' @return ok, est, var, se, ci and group fits.
proj_sandwich_two_sample <- function(X1, y1, X2, y2,
                                     tau, supp, x_new,
                                     lambda_c = 1.0,
                                     verbose = FALSE, solver = "OSQP", backend = c("native", "cvxr")) {
  backend <- match.arg(backend)
  n1 <- nrow(X1); n2 <- nrow(X2)
  
  g1 <- fit_one_proj_sandwich(
    X = X1, y = y1, n = n1, tau = tau,
    supp = supp, x_new = x_new,
    lambda_c = lambda_c,
    verbose = verbose, solver = solver, backend = backend
  )
  g2 <- fit_one_proj_sandwich(
    X = X2, y = y2, n = n2, tau = tau,
    supp = supp, x_new = x_new,
    lambda_c = lambda_c,
    verbose = verbose, solver = solver, backend = backend
  )
  
  ok1 <- is.finite(g1$est) && is.finite(g1$var) && (g1$var > 0)
  ok2 <- is.finite(g2$est) && is.finite(g2$var) && (g2$var > 0)
  
  if (!(ok1 && ok2)) {
    return(list(
      ok  = FALSE,
      est = NA_real_,
      var = NA_real_,
      se  = NA_real_,
      ci  = c(NA_real_, NA_real_)
    ))
  }
  
  est_delta <- g1$est - g2$est
  var_delta <- g1$var + g2$var
  se_delta  <- sqrt(var_delta)
  
  z <- qnorm(0.975)
  ci_delta <- c(est_delta - z * se_delta,
                est_delta + z * se_delta)
  
  list(
    ok       = TRUE,
    est      = est_delta,
    var      = var_delta,
    se       = se_delta,
    ci       = ci_delta,
    g1       = g1,
    g2       = g2
  )
}


  #' Create a deterministic first-row Monte Carlo engine.
  #' @param config Frozen n300-tau02 historical input, including pilot/support,
  #' loading, tuning constants, RNG kind and data/method seed bases.
  #' @return List containing run(rep_id), which returns one attempt without
  #' writing files, and the unchanged configuration. Errors remain failed
  #' attempts; their seeds are not replaced. Confidence intervals are two-sided
  #' 95% Wald intervals. reject_positive is the one-sided 5% test of delta <= 0.
  function(config) {
    force(config)
    for (package in c("quantreg", "Matrix", "osqp"))
      if (!requireNamespace(package, quietly = TRUE)) stop(paste("Required package is unavailable:", package))
    table1_validate_config(config)
    run <- function(rep_id) {
      if (length(rep_id) != 1L || !is.finite(rep_id) || rep_id != as.integer(rep_id) ||
          rep_id < 1L || rep_id > config$B) stop("rep_id must be in 1:config$B.")
      rep_id <- as.integer(rep_id)
      row <- data.frame(method = "IQTE-SC", rep_id = rep_id,
        data_seed = config$data_seed_base + rep_id,
        method_seed = config$method_seed_base + rep_id, ok = FALSE,
        estimate = NA_real_, se = NA_real_, true_delta = config$true_delta,
        covered = NA, length = NA_real_, reject_positive = NA,
        elapsed_seconds = NA_real_, error = "", ci_lower = NA_real_,
        ci_upper = NA_real_, stringsAsFactors = FALSE)
      started <- proc.time()[["elapsed"]]
      warnings <- character()
      tryCatch(withCallingHandlers({
        do.call(RNGkind, as.list(config$rng_kind)); set.seed(row$data_seed)
        data <- lapply(1:2, function(k) make_data(config$n[k], config$p,
          config$tau, config$rho, k, config$idx, config$x_new))
        actual_truth <- data[[1L]]$true_val - data[[2L]]$true_val
        truth_tolerance <- 64 * .Machine$double.eps * max(1, abs(config$true_delta))
        if (!is.finite(actual_truth) || abs(actual_truth - config$true_delta) > truth_tolerance)
          stop("Generated truth differs from frozen input.")
        row$true_delta <- actual_truth
        set.seed(row$method_seed)
        fit <- proj_sandwich_two_sample(data[[1L]]$X, data[[1L]]$y,
          data[[2L]]$X, data[[2L]]$y, config$tau, config$support, config$x_new,
          lambda_c = config$lambda_c, verbose = FALSE, solver = "OSQP", backend = "native")
        if (!isTRUE(fit$ok)) stop("IQTE-SC returned an unsuccessful fit.")
        if (!all(is.finite(c(fit$est, fit$var, fit$se))) || fit$var <= 0 || fit$se <= 0)
          stop("Invalid estimate or variance.")
        row$estimate <- fit$est
        row$se <- fit$se
        row$ci_lower <- fit$est - qnorm(0.975) * fit$se
        row$ci_upper <- fit$est + qnorm(0.975) * fit$se
        row$covered <- actual_truth >= row$ci_lower && actual_truth <= row$ci_upper
        row$length <- row$ci_upper - row$ci_lower
        row$reject_positive <- fit$est - qnorm(0.95) * fit$se > 0
        row$ok <- TRUE
      }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      }), error = function(e) {
        row$ok <<- FALSE
        row$estimate <<- NA_real_; row$se <<- NA_real_
        row$covered <<- NA; row$length <<- NA_real_; row$reject_positive <<- NA
        row$ci_lower <<- NA_real_; row$ci_upper <<- NA_real_
        row$error <<- conditionMessage(e)
      })
      row$elapsed_seconds <- proc.time()[["elapsed"]] - started
      attr(row, "warnings") <- unique(warnings)
      row
    }
    list(run = run, config = config)
  }
})


# ---- RS: unchanged verified numerical core in a private environment ----
# The final package contains this code inline in table1-functions.R; no source() calls
# or external method scripts are required. Historical inputs are embedded in table1_configs().
row1_make_rs_engine <- local({
# Standalone RS numerical core. Sourcing never starts a simulation.
# Original rank score objective, constraints and inference; direct native OSQP interface.
# Dependencies: quantreg, Matrix, osqp >= 1.0.0. Only OSQP is used.
# Source functions.R MD5: 506f5b97b54f85aad1ccd4376d54c2e6

#' Run an existing CVXR problem with OSQP and validate its solution.
#' @param problem A CVXR Problem; variable is its decision variable.
#' @param variable CVXR Variable whose numeric value is returned.
#' @param solver Must be "OSQP". No fallback solver is used.
#' @return Status, objective, numeric solution and solver statistics.
.solve_osqp <- function(problem, variable, solver = "OSQP") {
  if (!identical(toupper(solver), "OSQP")) stop("This study requires solver = 'OSQP'.")
  if ("psolve" %in% getNamespaceExports("CVXR")) {
    objective <- CVXR::psolve(problem, solver = "OSQP", warm_start = FALSE)
    result <- list(status = CVXR::status(problem), solver = "OSQP",
                   value = as.numeric(objective),
                   solution = as.numeric(CVXR::value(variable)),
                   statistics = CVXR::solver_stats(problem))
  } else {
    # Compatibility with the CVXR version used by the original scripts.
    old <- getExportedValue("CVXR", "solve")(problem, solver = "OSQP",
                                            warm_start = FALSE)
    result <- list(status = old$status, solver = "OSQP", value = old$value,
                   solution = as.numeric(old$getValue(variable)), statistics = NULL)
  }
  if (!identical(result$status, "optimal") || !length(result$solution) ||
      any(!is.finite(result$solution)) || !is.finite(result$value)) {
    stop(sprintf("OSQP did not return a finite optimal solution (status: %s).",
                 result$status))
  }
  result
}

#' Check the dimensions and support used by a quantile regression refit.
#' @param X,y Design matrix and response vector with matching sample sizes.
#' @param tau Quantile in (0,1).
#' @param supp Nonempty, distinct column indices, fewer than nrow(X).
#' @param x_new Loading vector of length ncol(X).
#' @return Invisibly TRUE; invalid input raises an informative error.
.check_refit <- function(X, y, tau, supp, x_new) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      length(y) != nrow(X) || any(!is.finite(y))) stop("Invalid X or y.")
  if (length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) stop("tau must be in (0,1).")
  if (!length(supp) || any(!is.finite(supp)) || any(supp != as.integer(supp)) ||
      anyDuplicated(supp) || any(supp < 1 | supp > ncol(X)) ||
      length(supp) >= nrow(X)) stop("supp must contain distinct valid columns, with length < n.")
  if (length(x_new) != ncol(X) || any(!is.finite(x_new))) stop("Invalid x_new.")
  invisible(TRUE)
}

#' Generate one group in the heteroscedastic t(5) simulation (Section 4.1).
#' @param n,p Sample size and dimension (p >= 11).
#' @param tau Quantile in (0,1); rho is the AR(1) correlation with abs(rho) < 1.
#' @param rho AR(1) correlation.
#' @param group Group 1 or 2; the noise multipliers are 4.5 and 1.
#' @param idx Columns used in the location component, originally 2:11.
#' @param x_new Numeric loading of length p.
#' @return List with X, y, beta_true, true_val and generation settings.
#' @details Draw order matches the original rowwise implementation.
make_data <- function(n, p, tau = 0.8, rho = 0.5,
                      group = c(1, 2), idx = 2:11, x_new = NULL) {
  if (length(n) != 1 || !is.finite(n) || n < 1 || n != as.integer(n) ||
      length(p) != 1 || !is.finite(p) || p < 11 || p != as.integer(p)) stop("Invalid n or p.")
  if (!is.finite(tau) || tau <= 0 || tau >= 1 || !is.finite(rho) || abs(rho) >= 1) stop("Invalid tau or rho.")
  if (length(x_new) != p || any(!is.finite(x_new))) stop("x_new must have length p.")
  if (any(!is.finite(idx)) || any(idx < 1 | idx > p) || any(idx != as.integer(idx))) stop("Invalid idx.")
  group <- match.arg(as.character(group), c("1","2"))
  group <- as.integer(group)
  
  gen_X_ar1 <- function(n, p, rho = 0.5) {
    X <- matrix(0, n, p)
    sd_eps <- sqrt(1 - rho^2)
    # Preserve the original rowwise RNG draw order, including unused e[1].
    draws <- matrix(rnorm(n * (p + 1L)), nrow = n, byrow = TRUE)
    X[, 1] <- draws[, p + 1L]
    for (j in 2:p) X[, j] <- rho * X[, j - 1L] + sd_eps * draws[, j]
    X
  }
  
  beta_list <- function(p, tau){
    b1 <- rep(0, p); b2 <- rep(0, p)
    b1[1] <- 4.5*qt(tau,5); b1[2] <- 1.2; b1[3] <- 1.125; b1[4] <- 1.6
    for(i in 1:7) b1[i+4] <- -1.6*i
    b2[1] <- 1*qt(tau,5); b2[2] <- 1.2; b2[3] <- 1.0; b2[4] <- 1.6
    for(i in 1:7) b2[i+4] <- 0.5*(i+5)
    list(b1 = b1, b2 = b2)
  }
  
  X <- gen_X_ar1(n, p, rho); X[, 1] <- abs(X[, 1])
  betas <- beta_list(p, tau)
  beta_true <- if (group == 1) betas$b1 else betas$b2
  y_lin <- as.vector(X[, idx, drop = FALSE] %*% beta_true[idx])
  a <- if (group == 1) 4.5 else 1.0
  eps <- rt(n,5)
  y <- y_lin + a * X[, 1] * eps
  
  true_val <- as.numeric(crossprod(x_new, beta_true))
  
  list(X = X, y = y, beta_true = beta_true, group = group, tau = tau, idx = idx,
       x_new = x_new, true_val = true_val)
}

# --- CI helper ---
#' Construct a normal confidence interval.
#' @param est,var Scalar estimate and estimated variance.
#' @param level Confidence level, default 0.95.
#' @return Numeric vector containing the lower and upper endpoints.
iqte_ci <- function(est, var, level = 0.95) {
  if (length(est) != 1 || !is.finite(est) || length(var) != 1 ||
      !is.finite(var) || var < 0) stop("CI requires a finite estimate and nonnegative variance.")
  if (length(level) != 1 || !is.finite(level) || level <= 0 || level >= 1) stop("level must be in (0,1).")
  z <- qnorm((1 + level) / 2)
  c(est - z * sqrt(var), est + z * sqrt(var))
}

# Solve for w_hat(τ; x_new) by convex QP:
#   minimize   sum_i w_i^2 * s_hat_i^2
#   subject to || x_new - (1/sqrt(n)) sum_i w_i X_i ||_∞ <= gamma / n
#' Solve the RS projection problem with OSQP.
#' @param X,x_new Design matrix and loading vector.
#' @param s_hat Reciprocal conditional density estimates, one per observation.
#' @param gamma Constraint constant; the actual bound is gamma/n.
#' @param eps Optional diagonal ridge, default zero.
#' @param solver Must be OSQP; backend chooses native bounds or CVXR reference.
#' @return Status, objective, n-dimensional w_hat and numerical diagnostics.
#' @details Native OSQP uses the original diagonal objective and combines the
#' two signed inequalities into one set of lower and upper bounds. No density
#' floor, ridge or change to the statistical tuning is introduced.
solve_rank_weights <- function(X, x_new, s_hat,
                               gamma, eps = 0,
                               solver = "OSQP", backend = c("native", "cvxr")) {
  started <- proc.time()[["elapsed"]]; backend <- match.arg(backend)
  if (!identical(toupper(solver), "OSQP")) stop("This study requires solver = 'OSQP'.")
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      nrow(X) < 1L || ncol(X) < 1L) stop("Invalid rank design matrix.")
  n <- nrow(X)
  p <- ncol(X)
  if (length(x_new) != p || length(s_hat) != n ||
      any(!is.finite(c(x_new, s_hat, gamma, eps))) || any(s_hat < 0) ||
      length(gamma) != 1 || gamma < 0 || length(eps) != 1 || eps < 0) {
    stop("Invalid rank projection dimensions, weights or tuning parameters.")
  }
  
  diagonal <- as.numeric(s_hat^2) + eps
  if (any(!is.finite(diagonal))) stop("Nonfinite rank objective weights.")
  A <- t(X) / sqrt(n); rhs <- gamma / n
  dual <- NULL
  if (backend == "native") {
    if (utils::packageVersion("osqp") < "1.0.0") stop("Native RS requires osqp >= 1.0.0.")
    qp <- osqp::osqp(P = Matrix::Diagonal(n, x = 2 * diagonal), q = numeric(n),
      A = Matrix::Matrix(A, sparse = TRUE), l = x_new - rhs, u = x_new + rhs,
      pars = list(eps_abs = 1e-5, eps_rel = 1e-5, max_iter = 10000L,
                  polishing = TRUE, verbose = FALSE))
    raw <- qp@Solve()
    if (!identical(raw$info$status, "solved") || length(raw$x) != n ||
        any(!is.finite(raw$x)) || !is.finite(raw$info$obj_val))
      stop(sprintf("OSQP did not solve the RS projection (status: %s).", raw$info$status))
    res <- list(status = "optimal", value = raw$info$obj_val,
                solution = as.numeric(raw$x), statistics = raw$info)
    dual <- as.numeric(raw$y)
  } else {
    w <- CVXR::Variable(n)
    prob <- CVXR::Problem(CVXR::Minimize(CVXR::quad_form(w, Matrix::Diagonal(n, x = diagonal))),
      list(A %*% w - x_new <= rhs, -(A %*% w - x_new) <= rhs))
    res <- .solve_osqp(prob, w, solver)
  }
  w_hat <- res$solution
  fitted <- as.numeric(A %*% w_hat)
  violation <- max(0, abs(fitted - x_new) - rhs)
  if (length(w_hat) != n || any(!is.finite(w_hat)) ||
      violation > 1e-3 * (1 + max(abs(x_new)) + rhs))
    stop("RS solution violates its original constraints beyond tolerance.")
  stationarity <- complementarity <- NA_real_
  if (!is.null(dual)) {
    if (length(dual) != p || any(!is.finite(dual))) stop("Invalid RS dual solution.")
    gradient <- 2 * diagonal * w_hat
    stationarity <- max(abs(gradient + as.numeric(crossprod(A, dual))))
    complementarity <- max(abs(pmax(dual, 0) * (x_new + rhs - fitted)),
                           abs(pmin(dual, 0) * (x_new - rhs - fitted)))
    if (stationarity > 1e-3 * (1 + max(abs(gradient))) ||
        complementarity > 1e-3 * (1 + abs(res$value))) stop("RS solution failed optimality checks.")
  }
  list(status = res$status, value = res$value, w_hat = w_hat,
       constraint_violation = violation, stationarity = stationarity,
       complementarity = complementarity, statistics = res$statistics, backend = backend,
       seconds = proc.time()[["elapsed"]] - started)
}

# Single-group rank-score debiased CQF:
# For one group (X, y), given tau, support supp, and x_new:
#   1) initial quantile regression beta_hat on supp
#   2) local slope s_hat_i from tau±h
#   3) f_hat_i^{-1} = s_hat_i
#   4) solve w_hat via solve_rank_weights
#   5) Q_hat(τ; x_new) = x_new' beta_hat_full + (1/sqrt(n)) sum_i
#         w_hat_i s_hat_i [tau - 1{Y_i <= X_i' beta_hat_full}]
#   6) var( Q_hat ) = tau(1 - tau)/n * sum_i w_hat_i^2 s_hat_i^2
#' Estimate a single-group functional with the rank score method.
#' @param X,y,tau,supp,x_new Sample, quantile, fixed support and loading.
#' @param gamma_rank Constraint constant passed to solve_rank_weights().
#' @param solver Must be OSQP; verbose controls printing.
#' @param verbose Whether to print a fit summary; backend chooses the OSQP interface.
#' @return Q_hat, var_Q, se_Q, weights, initial coefficients and sparsity estimates.
rank_deb_one <- function(X, y, tau, supp, x_new,
                         gamma_rank = 1.0,
                         solver = "OSQP",
                         verbose = TRUE, backend = c("native", "cvxr")) {
  started <- proc.time()[["elapsed"]]; backend <- match.arg(backend)
  .check_refit(X, y, tau, supp, x_new)
  n <- nrow(X)
  p <- ncol(X)
  
  # 1) initial quantile regression on selected support
  X_s <- X[, supp, drop = FALSE]
  # rq.fit.fnb is the same numerical routine used by rq(method="fn").
  beta_hat_supp <- as.numeric(quantreg::rq.fit.fnb(X_s, y, tau = tau)$coefficients)
  
  beta_full <- numeric(p)
  beta_full[supp] <- beta_hat_supp                   # embed into p-dim vector
  
  # linear predictor X beta
  eta <- as.numeric(X_s %*% beta_hat_supp)
  
  # 2) local slope s_hat via tau +/- h
  h <- min(c(tau * (1 - tau) / 2, n^(-1/6)))
  fit_lo <- quantreg::rq.fit.fnb(X_s, y, tau = tau - h)$coefficients
  fit_hi <- quantreg::rq.fit.fnb(X_s, y, tau = tau + h)$coefficients
  
  Q_lo <- as.numeric(X_s %*% fit_lo)
  Q_hi <- as.numeric(X_s %*% fit_hi)
  df   <- abs(Q_hi - Q_lo)
  s_hat <- df / (2 * h)     # this approximates dQ/dτ = 1 / f_{Y|X}
  if (any(!is.finite(c(beta_hat_supp, s_hat)))) stop("Nonfinite RS refit or sparsity estimate.")
  preparation_seconds <- proc.time()[["elapsed"]] - started
  
  # 3) f_hat_i^{-1} = s_hat_i, already stored as s_hat
  
  # 4) solve w_hat(τ; x_new)
  w_res <- solve_rank_weights(
    X     = X,
    x_new = x_new,
    s_hat = s_hat,
    gamma = gamma_rank,
    solver = solver, backend = backend
  )
  w_hat <- w_res$w_hat
  
  # 5) rank-score debiased CQF estimator
  # score_i = tau - 1{Y_i <= X_i' beta_full}
  score_vec <- tau - as.numeric(y <= eta)
  # correction term (1/sqrt(n)) sum_i w_i s_hat_i score_i
  corr <- sum(w_hat * s_hat * score_vec) / sqrt(n)
  init_val <- as.numeric(crossprod(x_new, beta_full))
  Q_hat <- init_val + corr
  
  # 6) variance: tau(1 - tau)/n * sum_i w_i^2 s_hat_i^2
  var_Q <- tau * (1 - tau) / n * sum((w_hat^2) * (s_hat^2))
  se_Q  <- sqrt(var_Q)
  
  if (verbose) {
    cat(sprintf("  init=%.4f  rank-deb=%.4f  se=%.4f\n",
                init_val, Q_hat, se_Q))
  }
  
  list(
    Q_hat   = Q_hat,
    var_Q   = var_Q,
    se_Q    = se_Q,
    w_hat   = w_hat,
    beta    = beta_full,
    s_hat   = s_hat,
    status  = w_res$status,
    projection = w_res,
    diagnostics = list(crossing_rate = mean(Q_hi < Q_lo), min_abs_eta = min(s_hat)),
    timing = c(prepare = preparation_seconds, projection = w_res$seconds,
               total = proc.time()[["elapsed"]] - started)
  )
}

# Two-sample HQTE based on rank-score debiased CQFs:
# alpha_hat(τ; x_new) = Q_hat1(τ; x_new) - Q_hat0(τ; x_new)
# var(alpha_hat)      = var_Q1 + var_Q2
#' Combine independent rank score estimates for group 1 minus group 2.
#' @param X1,y1,X2,y2 Samples from the two groups.
#' @param tau,supp,x_new Shared quantile, fixed support and loading.
#' @param gamma1_rank,gamma2_rank Group-specific rank constraint constants.
#' @param solver Must be OSQP; verbose controls printing.
#' @param verbose Whether to print group summaries; backend chooses the OSQP interface.
#' @return est, var, se, ci and individual group fits.
rank_deb_two_sample <- function(X1, y1,
                                X2, y2,
                                tau, supp,
                                x_new,
                                gamma1_rank = 1.0,
                                gamma2_rank = 1.0,
                                solver = "OSQP",
                                verbose = TRUE, backend = c("native", "cvxr")) {
  backend <- match.arg(backend)
  # group 1
  g1 <- rank_deb_one(X1, y1, tau = tau, supp = supp,
                     x_new = x_new,
                     gamma_rank = gamma1_rank,
                     solver = solver,
                     verbose = verbose, backend = backend)
  # group 2
  g2 <- rank_deb_one(X2, y2, tau = tau, supp = supp,
                     x_new = x_new,
                     gamma_rank = gamma2_rank,
                     solver = solver,
                     verbose = verbose, backend = backend)
  
  est_alpha <- g1$Q_hat - g2$Q_hat
  var_alpha <- g1$var_Q + g2$var_Q
  se_alpha  <- sqrt(var_alpha)
  ci_alpha  <- iqte_ci(est_alpha, var_alpha)
  
  list(
    est     = est_alpha,
    var     = var_alpha,
    se      = se_alpha,
    ci      = ci_alpha,
    g1      = g1,
    g2      = g2
  )
}


  #' Create a deterministic first-row Monte Carlo engine.
  #' @param config Frozen n300-tau02 historical input, including pilot/support,
  #' loading, tuning constants, RNG kind and data/method seed bases.
  #' @return List containing run(rep_id), which returns one attempt without
  #' writing files, and the unchanged configuration. Errors remain failed
  #' attempts; their seeds are not replaced. Confidence intervals are two-sided
  #' 95% Wald intervals. reject_positive is the one-sided 5% test of delta <= 0.
  function(config) {
    force(config)
    for (package in c("quantreg", "Matrix", "osqp"))
      if (!requireNamespace(package, quietly = TRUE)) stop(paste("Required package is unavailable:", package))
    table1_validate_config(config)
    run <- function(rep_id) {
      if (length(rep_id) != 1L || !is.finite(rep_id) || rep_id != as.integer(rep_id) ||
          rep_id < 1L || rep_id > config$B) stop("rep_id must be in 1:config$B.")
      rep_id <- as.integer(rep_id)
      row <- data.frame(method = "RS", rep_id = rep_id,
        data_seed = config$data_seed_base + rep_id,
        method_seed = config$method_seed_base + rep_id, ok = FALSE,
        estimate = NA_real_, se = NA_real_, true_delta = config$true_delta,
        covered = NA, length = NA_real_, reject_positive = NA,
        elapsed_seconds = NA_real_, error = "", ci_lower = NA_real_,
        ci_upper = NA_real_, stringsAsFactors = FALSE)
      started <- proc.time()[["elapsed"]]
      warnings <- character()
      tryCatch(withCallingHandlers({
        do.call(RNGkind, as.list(config$rng_kind)); set.seed(row$data_seed)
        data <- lapply(1:2, function(k) make_data(config$n[k], config$p,
          config$tau, config$rho, k, config$idx, config$x_new))
        actual_truth <- data[[1L]]$true_val - data[[2L]]$true_val
        truth_tolerance <- 64 * .Machine$double.eps * max(1, abs(config$true_delta))
        if (!is.finite(actual_truth) || abs(actual_truth - config$true_delta) > truth_tolerance)
          stop("Generated truth differs from frozen input.")
        row$true_delta <- actual_truth
        set.seed(row$method_seed)
        fit <- rank_deb_two_sample(data[[1L]]$X, data[[1L]]$y,
          data[[2L]]$X, data[[2L]]$y, tau = config$tau, supp = config$support,
          x_new = config$x_new, gamma1_rank = config$gamma1_rank,
          gamma2_rank = config$gamma2_rank, verbose = FALSE, solver = "OSQP", backend = "native")
        if (!all(is.finite(c(fit$est, fit$var, fit$se))) || fit$var <= 0 || fit$se <= 0)
          stop("Invalid estimate or variance.")
        row$estimate <- fit$est
        row$se <- fit$se
        row$ci_lower <- fit$est - qnorm(0.975) * fit$se
        row$ci_upper <- fit$est + qnorm(0.975) * fit$se
        row$covered <- actual_truth >= row$ci_lower && actual_truth <= row$ci_upper
        row$length <- row$ci_upper - row$ci_lower
        row$reject_positive <- fit$est - qnorm(0.95) * fit$se > 0
        row$ok <- TRUE
      }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      }), error = function(e) {
        row$ok <<- FALSE
        row$estimate <<- NA_real_; row$se <<- NA_real_
        row$covered <<- NA; row$length <<- NA_real_; row$reject_positive <<- NA
        row$ci_lower <<- NA_real_; row$ci_upper <<- NA_real_
        row$error <<- conditionMessage(e)
      })
      row$elapsed_seconds <- proc.time()[["elapsed"]] - started
      attr(row, "warnings") <- unique(warnings)
      row
    }
    list(run = run, config = config)
  }
})


# ---- Deb: unchanged verified numerical core in a private environment ----
# The final package contains this code inline in table1-functions.R; no source() calls
# or external method scripts are required. Historical inputs are embedded in table1_configs().
row1_make_deb_engine <- local({
# Standalone corrected Deb numerical core. Sourcing never starts a simulation.
# Exactly the approved definitions tested by the local 30-repetition study.
# Dependencies: quantreg, Matrix, osqp >= 1.0.0. Only OSQP is used.
# Source functions.R MD5: f0cc5be00cf8094f774aa9ada6fa96e9

#' Check the dimensions and support used by a quantile regression refit.
#' @param X,y Design matrix and response vector with matching sample sizes.
#' @param tau Quantile in (0,1).
#' @param supp Nonempty, distinct column indices, fewer than nrow(X).
#' @param x_new Loading vector of length ncol(X).
#' @return Invisibly TRUE; invalid input raises an informative error.
.check_refit <- function(X, y, tau, supp, x_new) {
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      length(y) != nrow(X) || any(!is.finite(y))) stop("Invalid X or y.")
  if (length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) stop("tau must be in (0,1).")
  if (!length(supp) || any(!is.finite(supp)) || any(supp != as.integer(supp)) ||
      anyDuplicated(supp) || any(supp < 1 | supp > ncol(X)) ||
      length(supp) >= nrow(X)) stop("supp must contain distinct valid columns, with length < n.")
  if (length(x_new) != ncol(X) || any(!is.finite(x_new))) stop("Invalid x_new.")
  invisible(TRUE)
}

#' Generate one group in the heteroscedastic t(5) simulation (Section 4.1).
#' @param n,p Sample size and dimension (p >= 11).
#' @param tau Quantile in (0,1); rho is the AR(1) correlation with abs(rho) < 1.
#' @param rho AR(1) correlation.
#' @param group Group 1 or 2; the noise multipliers are 4.5 and 1.
#' @param idx Columns used in the location component, originally 2:11.
#' @param x_new Numeric loading of length p.
#' @return List with X, y, beta_true, true_val and generation settings.
#' @details Draw order matches the original rowwise implementation.
make_data <- function(n, p, tau = 0.8, rho = 0.5,
                      group = c(1, 2), idx = 2:11, x_new = NULL) {
  if (length(n) != 1 || !is.finite(n) || n < 1 || n != as.integer(n) ||
      length(p) != 1 || !is.finite(p) || p < 11 || p != as.integer(p)) stop("Invalid n or p.")
  if (!is.finite(tau) || tau <= 0 || tau >= 1 || !is.finite(rho) || abs(rho) >= 1) stop("Invalid tau or rho.")
  if (length(x_new) != p || any(!is.finite(x_new))) stop("x_new must have length p.")
  if (any(!is.finite(idx)) || any(idx < 1 | idx > p) || any(idx != as.integer(idx))) stop("Invalid idx.")
  group <- match.arg(as.character(group), c("1","2"))
  group <- as.integer(group)
  
  gen_X_ar1 <- function(n, p, rho = 0.5) {
    X <- matrix(0, n, p)
    sd_eps <- sqrt(1 - rho^2)
    # Preserve the original rowwise RNG draw order, including unused e[1].
    draws <- matrix(rnorm(n * (p + 1L)), nrow = n, byrow = TRUE)
    X[, 1] <- draws[, p + 1L]
    for (j in 2:p) X[, j] <- rho * X[, j - 1L] + sd_eps * draws[, j]
    X
  }
  
  beta_list <- function(p, tau){
    b1 <- rep(0, p); b2 <- rep(0, p)
    b1[1] <- 4.5*qt(tau,5); b1[2] <- 1.2; b1[3] <- 1.125; b1[4] <- 1.6
    for(i in 1:7) b1[i+4] <- -1.6*i
    b2[1] <- 1*qt(tau,5); b2[2] <- 1.2; b2[3] <- 1.0; b2[4] <- 1.6
    for(i in 1:7) b2[i+4] <- 0.5*(i+5)
    list(b1 = b1, b2 = b2)
  }
  
  X <- gen_X_ar1(n, p, rho); X[, 1] <- abs(X[, 1])
  betas <- beta_list(p, tau)
  beta_true <- if (group == 1) betas$b1 else betas$b2
  y_lin <- as.vector(X[, idx, drop = FALSE] %*% beta_true[idx])
  a <- if (group == 1) 4.5 else 1.0
  eps <- rt(n,5)
  y <- y_lin + a * X[, 1] * eps
  
  true_val <- as.numeric(crossprod(x_new, beta_true))
  
  list(X = X, y = y, beta_true = beta_true, group = group, tau = tau, idx = idx,
       x_new = x_new, true_val = true_val)
}

# --- score ---
#' Evaluate the quantile score tau - 1(u <= 0).
#' @param u Numeric residuals; tau is the target quantile.
#' @param tau Quantile in (0,1).
#' @return Numeric score vector.
psi_tau <- function(u, tau) {
  tau - as.numeric(u <= 0)
}

#' Solve the actual coordinate QPs and aggregate their fitted directions.
#' @param X Finite n by p numeric design, with p >= 2.
#' @param x_new Loading of length p; exactly zero coordinates can be skipped.
#' @param gamma1,gamma2 Nonnegative bounds for ||Sigma m-e_j||_infinity
#' and ||Xm||_infinity, where Sigma=X'X/n.
#' @param eps Nonnegative ridge in the objective m'(Sigma+eps I)m.
#' @param reuse Reuse the OSQP problem and warm state, or create each problem anew.
#' @param representation Use observation space only when eps=0, n<p and X has
#' full row rank; otherwise auto uses the original coefficient formulation.
#' @param verbose Print progress every 100 coordinates.
#' @param keep_directions Retain each Xm for audit; the coefficient formulation
#' additionally retains each m. By default only their loading-weighted sum is kept.
#' @return z=sum_j x_new[j] X m_j, scalar status, per-coordinate numerical
#' diagnostics, formulation, QP counts and elapsed times. Every active coordinate
#' solves a distinct QP; no coordinate is manufactured by permutation.
#' @details With full row rank X and n<p, z_j=Xm_j can be any vector in R^n.
#' At eps=0 the exact equivalent QP minimizes ||z_j||^2/n subject to
#' ||X'z_j/n-e_j||_infinity<=gamma1 and ||z_j||_infinity<=gamma2.
#' This preserves the unique fitted direction even if m_j is not unique.
#' P and A are fixed across coordinates; only constraint bounds change.
deb_coordinate_projection <- function(X, x_new, gamma1, gamma2, eps = 0,
                                      reuse = c("warm", "none"),
                                      representation = c("auto", "coefficient", "observation"),
                                      verbose = FALSE, keep_directions = FALSE) {
  started <- proc.time()[["elapsed"]]
  reuse <- match.arg(reuse); representation <- match.arg(representation)
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      nrow(X) < 1L || ncol(X) < 2L || length(x_new) != ncol(X) ||
      !is.numeric(x_new) || any(!is.finite(x_new))) stop("Invalid Deb design or loading.")
  if (length(gamma1) != 1L || length(gamma2) != 1L || length(eps) != 1L ||
      any(!is.finite(c(gamma1, gamma2, eps))) || any(c(gamma1, gamma2, eps) < 0))
    stop("Deb bounds and ridge must be finite nonnegative scalars.")
  if (utils::packageVersion("osqp") < "1.0.0") stop("Direct Deb requires osqp >= 1.0.0.")
  n <- nrow(X); p <- ncol(X); coordinates <- which(x_new != 0)
  if (representation != "coefficient") {
    use_observation <- eps == 0 && n < p && qr(t(X), tol = 1e-10)$rank == n
    if (representation == "observation" && !use_observation)
      stop("Observation Deb requires eps=0, n<p and full row rank X.")
    representation <- if (use_observation) "observation" else "coefficient"
  }
  empty_diagnostics <- data.frame(coordinate = integer(), status = character(),
    iterations = integer(), objective = numeric(), max_violation = numeric(),
    stationarity = numeric(), complementarity = numeric(), seconds = numeric())
  if (!length(coordinates)) return(list(z = numeric(n), coordinates = coordinates,
    Z = if (keep_directions) matrix(numeric(), n, 0L) else NULL, M = NULL,
    status = "zero_loading", diagnostics = empty_diagnostics, qp_count = 0L,
    qp_seconds = 0, seconds = proc.time()[["elapsed"]] - started,
    representation = representation, reuse = reuse, gamma1 = gamma1, gamma2 = gamma2))
  if (representation == "observation") {
    P <- Matrix::Diagonal(n, x = rep(2 / n, n))
    A <- Matrix::Matrix(rbind(t(X) / n, diag(n)), sparse = TRUE)
    dimension <- n
  } else {
    Sigma <- crossprod(X) / n
    P <- Matrix::forceSymmetric(Matrix::Matrix(2 * Sigma, sparse = TRUE))
    if (eps > 0) P <- P + Matrix::Diagonal(p, x = rep(2 * eps, p))
    A <- Matrix::Matrix(rbind(Sigma, X), sparse = TRUE)
    dimension <- p
  }
  lower <- c(rep(-gamma1, p), rep(-gamma2, n))
  upper <- c(rep(gamma1, p), rep(gamma2, n))
  settings <- list(eps_abs = 1e-6, eps_rel = 1e-6, max_iter = 10000L,
                   verbose = FALSE, polishing = TRUE, warm_starting = TRUE)
  model <- NULL; previous <- NA_integer_; aggregate <- numeric(n)
  Z <- if (keep_directions) matrix(NA_real_, n, length(coordinates)) else NULL
  M <- if (keep_directions && representation == "coefficient")
    matrix(NA_real_, p, length(coordinates)) else NULL
  diagnostics <- vector("list", length(coordinates)); qp_started <- proc.time()[["elapsed"]]
  for (i in seq_along(coordinates)) {
    j <- coordinates[i]; tick <- proc.time()[["elapsed"]]
    if (i > 1L) {
      lower[previous] <- -gamma1; upper[previous] <- gamma1
    }
    lower[j] <- 1 - gamma1; upper[j] <- 1 + gamma1
    if (is.null(model) || reuse == "none") {
      model <- osqp::osqp(P = P, q = numeric(dimension), A = A,
                          l = lower, u = upper, pars = settings)
    } else model@Update(l = lower, u = upper)
    answer <- model@Solve()
    if (!identical(answer$info$status, "solved") ||
        length(answer$x) != dimension || any(!is.finite(answer$x)) ||
        length(answer$y) != nrow(A) || any(!is.finite(answer$y)))
      stop(sprintf("Deb coordinate %d: OSQP status %s.", j, answer$info$status))
    solution <- as.numeric(answer$x); dual <- as.numeric(answer$y)
    fitted_constraints <- as.numeric(A %*% solution)
    violation <- max(0, lower - fitted_constraints, fitted_constraints - upper)
    gradient <- as.numeric(P %*% solution)
    stationarity <- max(abs(gradient + as.numeric(crossprod(A, dual))))
    complementarity <- max(abs(pmax(dual, 0) * (upper - fitted_constraints)),
                           abs(pmin(dual, 0) * (lower - fitted_constraints)))
    objective <- sum(solution * gradient) / 2
    if (!all(is.finite(c(violation, stationarity, complementarity, objective))) ||
        violation > 1e-5 * (1 + max(gamma1, gamma2)) ||
        stationarity > 1e-4 * (1 + max(abs(gradient))) ||
        complementarity > 1e-4 * (1 + abs(objective)))
      stop(sprintf(paste0("Deb coordinate %d: numerical checks failed ",
                          "(primal %.3g, stationarity %.3g, complementarity %.3g)."),
                   j, violation, stationarity, complementarity))
    z <- if (representation == "observation") solution else as.numeric(X %*% solution)
    aggregate <- aggregate + x_new[j] * z
    if (keep_directions) {
      Z[, i] <- z
      if (!is.null(M)) M[, i] <- solution
    }
    diagnostics[[i]] <- data.frame(coordinate = j, status = answer$info$status,
      iterations = answer$info$iter, objective = objective, max_violation = violation,
      stationarity = stationarity, complementarity = complementarity,
      seconds = proc.time()[["elapsed"]] - tick)
    previous <- j
    if (verbose && (i %% 100L == 0L || i == length(coordinates))) {
      cat(sprintf("Deb coordinate %d/%d: %.2f seconds\n", i, length(coordinates),
                  proc.time()[["elapsed"]] - started)); flush.console()
    }
  }
  list(z = aggregate, coordinates = coordinates, Z = Z, M = M, status = "solved",
       diagnostics = do.call(rbind, diagnostics), qp_count = length(coordinates),
       qp_seconds = proc.time()[["elapsed"]] - qp_started,
       seconds = proc.time()[["elapsed"]] - started,
       representation = representation, reuse = reuse,
       gamma1 = gamma1, gamma2 = gamma2, settings = settings)
}

#' Compute one Deb functional using reciprocal conditional density in its score.
#' @param X,y,tau,supp,x_new Design, response, quantile, refit support and loading.
#' @param gamma1_factor,gamma2_factor Multipliers for the coordinate QP bounds.
#' @param eps,reuse,representation,verbose See deb_coordinate_projection().
#' @return Functional estimate, variance, initial coefficients, sparsity estimates,
#' aggregate fitted projection and numerical diagnostics/timing.
#' @details The lasso initialization, finite difference bandwidth and absolute
#' sparsity estimate retain the legacy definitions. No loading-specific QP is
#' substituted for the coordinate QPs. Summation avoids forming p by p M and H.
.qte_deb_group <- function(X, y, tau, supp, x_new, gamma1_factor, gamma2_factor,
                           eps, reuse, representation, verbose) {
  started <- proc.time()[["elapsed"]]; n <- nrow(X); p <- ncol(X)
  fit <- quantreg::rq.fit.lasso(x = X, y = y, tau = tau)
  beta_init <- as.numeric(fit$coefficients)
  if (length(beta_init) != p || any(!is.finite(beta_init)))
    stop("Nonfinite Deb initial coefficients.")
  initial_seconds <- proc.time()[["elapsed"]] - started
  projection <- deb_coordinate_projection(X, x_new,
    gamma1_factor * sqrt(log(p) / n), gamma2_factor * sqrt(log(p)),
    eps, reuse, representation, verbose)
  density_started <- proc.time()[["elapsed"]]
  h <- min(tau * (1 - tau) / 2, n^(-1/6))
  X_s <- X[, supp, drop = FALSE]
  lo <- quantreg::rq(y ~ X_s - 1, tau = tau - h, method = "fn")
  hi <- quantreg::rq(y ~ X_s - 1, tau = tau + h, method = "fn")
  Q_lo <- as.numeric(X_s %*% stats::coef(lo))
  Q_hi <- as.numeric(X_s %*% stats::coef(hi))
  s_hat <- abs(Q_hi - Q_lo) / (2 * h)
  if (any(!is.finite(s_hat))) stop("Nonfinite Deb conditional sparsity estimate.")
  density_seconds <- proc.time()[["elapsed"]] - density_started
  residual <- as.numeric(y - X %*% beta_init)
  z <- projection$z
  est <- sum(x_new * beta_init) + sum(z * s_hat * psi_tau(residual, tau)) / n
  variance <- tau * (1 - tau) * sum((z * s_hat)^2) / n^2
  if (!is.finite(est) || !is.finite(variance) || variance < 0)
    stop("Invalid Deb estimate or variance.")
  list(est = est, var = variance, se = sqrt(variance), beta_init = beta_init,
       s_hat = s_hat, h = h, z = z, status = projection$status,
       projection = projection,
       timing = c(initial_seconds = initial_seconds,
                  projection_seconds = projection$seconds,
                  density_seconds = density_seconds,
                  total_seconds = proc.time()[["elapsed"]] - started))
}

#' Estimate the two-group functional using directly optimized coordinate Deb.
#' @param X1,X2,y1,y2 Designs and responses of the independent groups.
#' @param tau,supp,x_new Quantile, fixed density-refit support and loading.
#' @param gamma1_factor,gamma2_factor Historical nonnegative constraint factors.
#' @param eps Optional nonnegative ridge in each coordinate objective.
#' @param solver Must be OSQP, using native osqp >= 1.0.0.
#' @param reuse,representation,verbose See deb_coordinate_projection().
#' @return est, var, se, scalar statuses, both groups' numerical diagnostics,
#' QP count and total elapsed time. Full projection matrices are not materialized.
#' @details This is a coordinate Deb adaptation using conditional sparsity
#' s_hat=1/f_hat in the correction score. Its group variance is
#' tau(1-tau) x_new' M H M' x_new/n, with H=X'diag(s_hat^2)X/n.
#' It corrects the legacy missing score weight and missing transpose, and solves
#' every active coordinate QP instead of permuting the first direction.
#' The two groups retain the original initialization/RNG order. This adaptation
#' is not claimed to reproduce a reference paper's procedure verbatim or to have
#' validated coverage for arbitrary loadings. The historical permutation shortcut is not used here.
qte_deb <- function(X1, X2, y1, y2, tau, supp, x_new,
                    gamma1_factor = 2, gamma2_factor = 2, eps = 0,
                    solver = "OSQP", reuse = c("warm", "none"),
                    representation = c("auto", "coefficient", "observation"),
                    verbose = FALSE) {
  started <- proc.time()[["elapsed"]]
  reuse <- match.arg(reuse); representation <- match.arg(representation)
  if (length(solver) != 1L || !identical(toupper(solver), "OSQP"))
    stop("Deb requires solver = 'OSQP'.")
  .check_refit(X1, y1, tau, supp, x_new)
  .check_refit(X2, y2, tau, supp, x_new)
  if (ncol(X1) != ncol(X2) || ncol(X1) < 2L) stop("Invalid Deb design dimensions.")
  if (length(gamma1_factor) != 1L || length(gamma2_factor) != 1L ||
      length(eps) != 1L || any(!is.finite(c(gamma1_factor, gamma2_factor, eps))) ||
      any(c(gamma1_factor, gamma2_factor, eps) < 0))
    stop("Deb factors and ridge must be finite nonnegative scalars.")
  if (!any(x_new != 0)) stop("Deb inference requires a nonzero loading.")
  g1 <- .qte_deb_group(X1, y1, tau, supp, x_new, gamma1_factor, gamma2_factor,
                       eps, reuse, representation, verbose)
  g2 <- .qte_deb_group(X2, y2, tau, supp, x_new, gamma1_factor, gamma2_factor,
                       eps, reuse, representation, verbose)
  variance <- g1$var + g2$var; estimate <- g1$est - g2$est
  if (!is.finite(estimate) || !is.finite(variance) || variance <= 0)
    stop("Deb produced a nonpositive/nonfinite variance; no valid Wald interval.")
  list(est = estimate, var = variance, se = sqrt(variance),
       status1 = g1$status, status2 = g2$status, groups = list(g1, g2),
       qp_count = g1$projection$qp_count + g2$projection$qp_count,
       timing = c(total_seconds = proc.time()[["elapsed"]] - started))
}


  #' Create a deterministic first-row Monte Carlo engine.
  #' @param config Frozen n300-tau02 historical input, including pilot/support,
  #' loading, tuning constants, RNG kind and data/method seed bases.
  #' @return List containing run(rep_id), which returns one attempt without
  #' writing files, and the unchanged configuration. Errors remain failed
  #' attempts; their seeds are not replaced. Confidence intervals are two-sided
  #' 95% Wald intervals. reject_positive is the one-sided 5% test of delta <= 0.
  function(config) {
    force(config)
    for (package in c("quantreg", "Matrix", "osqp"))
      if (!requireNamespace(package, quietly = TRUE)) stop(paste("Required package is unavailable:", package))
    table1_validate_config(config)
    run <- function(rep_id) {
      if (length(rep_id) != 1L || !is.finite(rep_id) || rep_id != as.integer(rep_id) ||
          rep_id < 1L || rep_id > config$B) stop("rep_id must be in 1:config$B.")
      rep_id <- as.integer(rep_id)
      row <- data.frame(method = "Deb", rep_id = rep_id,
        data_seed = config$data_seed_base + rep_id,
        method_seed = config$method_seed_base + rep_id, ok = FALSE,
        estimate = NA_real_, se = NA_real_, true_delta = config$true_delta,
        covered = NA, length = NA_real_, reject_positive = NA,
        elapsed_seconds = NA_real_, error = "", ci_lower = NA_real_,
        ci_upper = NA_real_, stringsAsFactors = FALSE)
      started <- proc.time()[["elapsed"]]
      warnings <- character()
      tryCatch(withCallingHandlers({
        do.call(RNGkind, as.list(config$rng_kind)); set.seed(row$data_seed)
        data <- lapply(1:2, function(k) make_data(config$n[k], config$p,
          config$tau, config$rho, k, config$idx, config$x_new))
        actual_truth <- data[[1L]]$true_val - data[[2L]]$true_val
        truth_tolerance <- 64 * .Machine$double.eps * max(1, abs(config$true_delta))
        if (!is.finite(actual_truth) || abs(actual_truth - config$true_delta) > truth_tolerance)
          stop("Generated truth differs from frozen input.")
        row$true_delta <- actual_truth
        set.seed(row$method_seed)
        fit <- qte_deb(data[[1L]]$X, data[[2L]]$X, data[[1L]]$y, data[[2L]]$y,
          config$tau, config$support, config$x_new, config$gamma1_factor, config$gamma2_factor,
          eps = 0, solver = "OSQP", reuse = "warm", representation = "auto")
        if (!all(is.finite(c(fit$est, fit$var, fit$se))) || fit$var <= 0 || fit$se <= 0)
          stop("Invalid estimate or variance.")
        row$estimate <- fit$est
        row$se <- fit$se
        row$ci_lower <- fit$est - qnorm(0.975) * fit$se
        row$ci_upper <- fit$est + qnorm(0.975) * fit$se
        row$covered <- actual_truth >= row$ci_lower && actual_truth <= row$ci_upper
        row$length <- row$ci_upper - row$ci_lower
        row$reject_positive <- fit$est - qnorm(0.95) * fit$se > 0
        row$ok <- TRUE
      }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      }), error = function(e) {
        row$ok <<- FALSE
        row$estimate <<- NA_real_; row$se <<- NA_real_
        row$covered <<- NA; row$length <<- NA_real_; row$reject_positive <<- NA
        row$ci_lower <<- NA_real_; row$ci_upper <<- NA_real_
        row$error <<- conditionMessage(e)
      })
      row$elapsed_seconds <- proc.time()[["elapsed"]] - started
      attr(row, "warnings") <- unique(warnings)
      row
    }
    list(run = run, config = config)
  }
})

# ---- Simulation, validation and reporting ----

row1_require <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}
row1_methods <- c('IQTE', 'IQTE-SC', 'RS', 'Deb')
row1_keys <- c('iqte', 'sc', 'rs', 'deb')

#' Validate a numeric quantity using a scale-dependent floating-point tolerance.
#' Identifiers and seeds are checked exactly elsewhere, never with this function.
row1_near <- function(actual, expected, multiplier = 64) {
  length(actual) == length(expected) && all(is.finite(actual)) && all(is.finite(expected)) &&
    all(abs(actual - expected) <= multiplier * .Machine$double.eps * pmax(1, abs(expected)))
}
#' Initialize method-local environments so identical helper names cannot collide.
row1_engines <- function(configs) {
  setNames(list(row1_make_iqte_engine(configs$iqte), row1_make_sc_engine(configs$sc),
    row1_make_rs_engine(configs$rs), row1_make_deb_engine(configs$deb)), row1_keys)
}
#' Validate both provenance and statistical identities of a completed attempt.
#' True-effect comparisons retain the previously validated roundoff tolerance.
row1_validate <- function(object, identity, config, method, rep_id) {
  row1_require(is.list(object) && identical(object$identity, identity), 'Simulation provenance mismatch.')
  r <- object$row
  fields <- c('method','rep_id','data_seed','method_seed','ok','estimate','se','true_delta',
              'covered','length','reject_positive','elapsed_seconds','error','ci_lower','ci_upper')
  row1_require(is.data.frame(r) && nrow(r) == 1L && all(fields %in% names(r)), 'Invalid result schema.')
  row1_require(identical(r$method, method) && r$rep_id == rep_id &&
    r$data_seed == config$data_seed_base + rep_id && r$method_seed == config$method_seed_base + rep_id,
    'Result method, replicate ID or seed mismatch.')
  row1_require(is.logical(r$ok) && !is.na(r$ok) && row1_near(r$true_delta, config$true_delta),
    'Invalid success flag or true effect (beyond floating-point tolerance).')
  row1_require(is.finite(r$elapsed_seconds) && r$elapsed_seconds >= 0, 'Invalid elapsed time.')
  if (r$ok) {
    row1_require(all(is.finite(c(r$estimate,r$se,r$ci_lower,r$ci_upper,r$length))) && r$se > 0 &&
      r$length > 0 && r$ci_lower <= r$estimate && r$ci_upper >= r$estimate,
      'Successful result contains invalid estimates or interval.')
    row1_require(row1_near(r$length, r$ci_upper - r$ci_lower, 1e5) &&
      row1_near((r$ci_lower + r$ci_upper)/2, r$estimate, 1e5), 'Inconsistent confidence interval.')
    row1_require(is.logical(r$covered) && !is.na(r$covered) &&
      identical(r$covered, r$true_delta >= r$ci_lower && r$true_delta <= r$ci_upper), 'Coverage flag mismatch.')
    row1_require(is.logical(r$reject_positive) && !is.na(r$reject_positive) &&
      identical(r$reject_positive, r$estimate - stats::qnorm(.95) * r$se > 0), 'One-sided rejection flag mismatch.')
    row1_require(!nzchar(r$error), 'Successful attempt contains an error message.')
  } else {
    row1_require(nzchar(r$error) && is.na(r$covered) && is.na(r$reject_positive),
      'Failed attempts must retain errors and undefined inference flags.')
  }
  r
}

row1_mean <- function(x) if (length(x)) mean(x) else NA_real_

#' Summarize every planned attempt. Coverage and positive rejection use all B
#' completed attempts as denominator; failed fits count as no coverage/rejection.
#' Bias, length and average estimated SE use successful fits, with counts exposed.
row1_statistics <- function(rows) do.call(rbind, lapply(row1_methods, function(method) {
  r <- rows[rows$method == method, , drop = FALSE]; good <- r[r$ok, , drop = FALSE]
  coverage <- sum(r$ok & r$covered, na.rm = TRUE) / nrow(r)
  data.frame(method = method, n_attempted = nrow(r), n_success = nrow(good), n_failed = sum(!r$ok),
    coverage = coverage, coverage_MCSE = sqrt(coverage * (1 - coverage) / nrow(r)),
    length = row1_mean(good$length),
    rejection_rate = sum(r$ok & r$reject_positive, na.rm = TRUE) / nrow(r),
    bias = row1_mean(good$estimate - good$true_delta), se = row1_mean(good$se),
    coverage_success_only = row1_mean(good$covered),
    rejection_success_only = row1_mean(good$reject_positive),
    empirical_sd = if (nrow(good)>1L) stats::sd(good$estimate) else NA_real_,
    mean_seconds = row1_mean(r$elapsed_seconds), stringsAsFactors = FALSE)
}))

#' Query a system command without making it a requirement for running the study.
#' @return Output lines, or character(0) when the optional query is unavailable.
table1_query <- function(command, args = character()) {
  tryCatch(suppressWarnings(system2(command, args, stdout = TRUE, stderr = FALSE,
                                   timeout = 8)), error = function(e) character())
}

#' Choose a conservative number of independent Monte Carlo workers.
#' @param workers NULL selects automatically; an integer requests a manual limit.
#' @param tasks Number of repetitions in a configuration.
#' @details B never changes with hardware. Automatic selection uses the smaller
#' of detected physical cores and the available CPU limit, leaving one CPU
#' available when possible and always selecting at least one worker. The number
#' of tasks also limits the pool. Memory is not queried or used for selection.
#' Users can set workers explicitly in table1-main.R.
#' @return List with workers and the observed CPU information.
table1_resources <- function(workers = NULL, tasks = 1000L) {
  # GNU nproc interprets OMP_NUM_THREADS as a CPU limit. That variable controls
  # BLAS threads here, not the number of independent R workers.
  omp_names <- c('OMP_NUM_THREADS','OMP_THREAD_LIMIT')
  omp_values <- Sys.getenv(omp_names,unset=NA_character_)
  on.exit({
    for(i in seq_along(omp_names)) {
      if(is.na(omp_values[i])) Sys.unsetenv(omp_names[i])
      else do.call(Sys.setenv,setNames(list(omp_values[i]),omp_names[i]))
    }
  },add=TRUE)
  Sys.unsetenv(omp_names)
  positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1
  logical <- suppressWarnings(parallel::detectCores(logical = TRUE))
  physical <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (!positive(logical)) logical <- 1L
  if (!positive(physical)) physical <- logical
  system <- Sys.info()[['sysname']]
  cpu_limit <- logical
  if (identical(system, 'Linux')) {
    # detectCores(logical=FALSE) does not distinguish physical CPUs on Linux.
    if (nzchar(Sys.which('lscpu'))) {
      lines <- table1_query(Sys.which('lscpu'), '-p=CORE,SOCKET')
      pairs <- unique(lines[grepl('^[0-9]+,[0-9]+$', lines)])
      if (length(pairs)) physical <- length(pairs)
    }
    if (nzchar(Sys.which('nproc'))) {
      allowed <- suppressWarnings(as.numeric(table1_query(Sys.which('nproc'))[1L]))
      if (positive(allowed)) cpu_limit <- min(cpu_limit, allowed)
    }
    # Common cgroup v2 quota; optional parallelly handles more complex layouts.
    quota_file <- '/sys/fs/cgroup/cpu.max'
    if (file.exists(quota_file)) {
      q <- strsplit(readLines(quota_file, warn = FALSE)[1L], '[[:space:]]+')[[1L]]
      values <- suppressWarnings(as.numeric(q))
      if (length(values) == 2L && all(is.finite(values)) && all(values > 0))
        cpu_limit <- min(cpu_limit, max(1L, floor(values[1L] / values[2L])))
    }
  }
  if (requireNamespace('parallelly', quietly = TRUE)) {
    available <- tryCatch(as.numeric(parallelly::availableCores()), error = function(e) NA_real_)
    if (positive(available)) cpu_limit <- min(cpu_limit, available)
  }
  for (name in c('SLURM_CPUS_PER_TASK', 'PBS_NP', 'NSLOTS')) {
    allocated <- suppressWarnings(as.numeric(Sys.getenv(name, unset = NA_character_)))
    if (positive(allocated)) cpu_limit <- min(cpu_limit, allocated)
  }
  physical <- max(1L, min(physical, logical))
  automatic <- is.null(workers)
  if (automatic) {
    selected <- min(tasks, max(1L, min(physical,cpu_limit)-1L))
  } else {
    row1_require(length(workers)==1L && is.numeric(workers) && is.finite(workers) &&
      workers>=1 && workers==floor(workers), 'workers must be NULL or a positive integer.')
    selected <- min(tasks, workers, cpu_limit)
    if (selected < workers) message('workers reduced to the detected CPU/task limit: ',selected)
  }
  list(workers=as.integer(selected), physical_cpus=physical, logical_cpus=logical,
       cpu_limit=cpu_limit, automatic=automatic)
}

#' Validate one embedded method configuration before initializing the solver.
table1_validate_config <- function(config) {
  row1_require(is.list(config) && length(config$n)==2L && all(config$n>0) &&
    config$p==600L && config$tau %in% c(.2,.5,.8) && length(config$x_new)==600L &&
    all(is.finite(config$x_new)) && length(config$support)>0L &&
    all(config$support>=1L & config$support<=600L) && !anyDuplicated(config$support) &&
    is.finite(config$true_delta) && config$B>=1L &&
    length(config$data_seed_base)==1L && length(config$method_seed_base)==1L,
    'Invalid embedded Table 1 configuration.')
  invisible(TRUE)
}

#' Check installed dependencies and resolve the prespecified configurations.
#' This reads no external tuning, loading, pilot, template or result files.
table1_check <- function(source_file, n=c(300L,300L), p=600L, tau=.2,
                         B=1000L, run_all=FALSE, workers=NULL) {
  row1_require(length(B)==1L && is.numeric(B) && is.finite(B) && B>=1 && B==floor(B) && B<=1e6,
               'B must be an integer between 1 and 1000000.')
  row1_require(is.logical(run_all) && length(run_all)==1L && !is.na(run_all), 'run_all must be TRUE or FALSE.')
  packages <- c('quantreg','Matrix','osqp')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  row1_require(!length(missing),paste('Install the missing R packages before running:',paste(missing,collapse=', '),
                                    '\nFor example: install.packages(c("quantreg", "Matrix", "osqp"))'))
  row1_require(utils::packageVersion('osqp') >= '1.0.0','The native solver requires osqp >= 1.0.0.')
  runtime <- list(R=as.character(getRversion()), packages=setNames(vapply(packages,
    function(x)as.character(utils::packageVersion(x)),character(1)),packages))
  if(run_all) {
    scenarios <- data.frame(n1=rep(c(300L,500L,900L),each=3L),
      n2=rep(c(300L,550L,800L),each=3L), tau=rep(c(.2,.5,.8),3L))
  } else {
    row1_require(length(n)==2L && is.numeric(n) && all(is.finite(n)) &&
      all(n==floor(n)) && length(tau)==1L && is.finite(tau), 'Invalid n or tau.')
    scenarios <- data.frame(n1=n[1L],n2=n[2L],tau=tau)
  }
  configs <- lapply(seq_len(nrow(scenarios)),function(i)
    table1_configs(c(scenarios$n1[i],scenarios$n2[i]),p,scenarios$tau[i],as.integer(B)))
  for(cfg in configs) for(method in cfg) table1_validate_config(method)
  scenarios$setting <- vapply(configs,function(x)x$iqte$setting,character(1))
  names(configs) <- scenarios$setting
  resources <- table1_resources(workers,B)
  identity <- list(schema='table1-reviewer-v1',B=as.integer(B),scenarios=scenarios,
    functions_md5=unname(as.character(tools::md5sum(source_file))),configs=configs,runtime=runtime)
  list(configs=configs,scenarios=scenarios,resources=resources,identity=identity)
}

#' Compute all four methods for a single historical replicate ID.
#' A method failure is an observed failed attempt, never replaced by a new seed.
table1_run_methods <- function(rep_id, engines) {
  result <- lapply(engines,function(engine)engine$run(rep_id))
  for(i in seq_along(result)) cat(sprintf('%s rep=%d ok=%s elapsed=%.2fs\n',
    row1_methods[i],rep_id,result[[i]]$ok,result[[i]]$elapsed_seconds))
  flush.console()
  result
}
table1_worker_run <- function(rep_id) table1_run_methods(rep_id,get('.table1_worker_engines',envir=.GlobalEnv))

#' Compute summary statistics from attempts held in memory.
#' The workbook contains one row per configuration and the exact Table 1 columns.
table1_finish <- function(state, output_file) {
  checked <- state$identity
  all_rows <- list(); all_summary <- list()
  for(s in seq_len(nrow(checked$scenarios))) {
    scenario <- checked$scenarios[s,]; setting <- scenario$setting
    expected <- paste(setting,seq_len(checked$B),sep='/')
    row1_require(all(expected %in% names(state$attempts)),paste('Incomplete simulation:',setting))
    records <- state$attempts[expected]
    rows <- do.call(rbind,lapply(seq_along(records),function(j)do.call(rbind,lapply(1:4,function(i){
      r <- row1_validate(list(identity=checked,row=records[[j]][[i]]),checked,
        checked$configs[[setting]][[i]],row1_methods[i],j)
      r[,c('method','rep_id','data_seed','method_seed','ok','estimate','se','true_delta',
        'covered','length','reject_positive','elapsed_seconds','error','ci_lower','ci_upper'),drop=FALSE]
    }))))
    rownames(rows) <- NULL
    summary <- row1_statistics(rows)
    for(object in c('rows','summary')) {
      x <- get(object); x$setting<-setting; x$n1<-scenario$n1; x$n2<-scenario$n2
      x$p<-600L; x$tau<-scenario$tau
      if(object=='summary') x$true_delta<-checked$configs[[setting]]$iqte$true_delta
      assign(object,x)
    }
    all_rows[[s]]<-rows; all_summary[[s]]<-summary
  }
  state$rows<-do.call(rbind,all_rows); state$summary<-do.call(rbind,all_summary)
  state$diagnostics<-list(
    scope=paste(checked$B,'prespecified attempts per method and configuration'),
    coverage='covered successful fits / all planned attempts; failed attempts count as not covered',
    rejection='one-sided alpha=.05; estimate-qnorm(.95)*SE > 0; H0: Delta<=0',
    successful_statistics='Bias=mean(estimate-truth), Length=mean(CI width), SE=mean(estimated SE); successful fits only',
    failure_policy='failed attempts retained with the original seeds; no replacement samples',
    seeds='Embedded historical data and method seed bases plus rep_id; independent of worker count',
    input_policy='Historical tuning, loading and pilot support are defined in table1-functions.R; no external input files',
    truth_validation='64 * machine epsilon * max(1,abs(frozen truth))',
    execution=paste('workers=',state$resources$workers,'; elapsed seconds=',format(state$elapsed_seconds,digits=8)),
    cpu=paste('detected physical=',state$resources$physical_cpus,'; logical=',state$resources$logical_cpus),
    runtime=paste(checked$runtime$R,paste(names(checked$runtime$packages),checked$runtime$packages,collapse='; ')),
    completed_utc=format(Sys.time(),tz='UTC',usetz=TRUE))
  state$output_file<-output_file; state$session<-capture.output(sessionInfo())
  exported<-tryCatch({row1_write_excel(state$summary,state$diagnostics,output_file);TRUE},
                     error=function(e)e)
  if(inherits(exported,'error')) {
    state$status<-'export_failed'; state$export_error<-conditionMessage(exported)
    warning('Computation is complete but Excel export failed: ',state$export_error,
      '\nResults remain in the returned object. Close the workbook and call table1_export(simulation).',
      call.=FALSE)
    return(invisible(state))
  }
  state$status<-'complete'
  print(state$summary[,c('setting','method','n_attempted','n_success','n_failed','coverage','length','rejection_rate','bias','se')],row.names=FALSE)
  cat('Results:',normalizePath(output_file,winslash='/'),'\n')
  invisible(state)
}

#' Retry exporting a completed simulation kept in the R session, without refitting.
#' @param simulation Object returned by table1_run(), normally named simulation.
#' @param output_file Existing-directory path; defaults to the original destination.
#' @return Invisibly the destination path. Only the Excel workbook is saved.
table1_export <- function(simulation,output_file=simulation$output_file) {
  row1_require(is.list(simulation) && is.data.frame(simulation$summary) &&
    nrow(simulation$summary)>0L && is.list(simulation$diagnostics), 'No completed summary to export.')
  row1_write_excel(simulation$summary,simulation$diagnostics,output_file)
  message('Results: ',normalizePath(output_file,winslash='/'))
  invisible(output_file)
}

#' Run Table 1 using one master and a portable PSOCK worker pool.
#' @param source_file Absolute path to this table1-functions.R, passed by table1-main.R.
#' @param n,p,tau Single configuration; ignored n/tau when run_all=TRUE.
#' @param B Repetitions per method/configuration, always 1000 by default.
#' @param workers NULL for hardware-aware selection, or a positive integer.
#' @param output_file Destination for the only persistent output, results1.xlsx.
#' @param check_only TRUE validates setup without fitting or writing a file.
#' @details Attempts remain in memory until the final Excel export. There are no
#' checkpoint, RDS, CSV or log files. An interrupted run must be restarted.
#' Seeds do not depend on workers. Failed attempts are retained, not rerolled.
table1_run <- function(source_file,n=c(300L,300L),p=600L,tau=.2,B=1000L,
                      run_all=FALSE,workers=NULL,output_file=NULL,check_only=FALSE) {
  row1_require(is.logical(check_only) && length(check_only)==1L && !is.na(check_only),'check_only must be TRUE or FALSE.')
  Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
    VECLIB_MAXIMUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
  source_file<-normalizePath(source_file,winslash='/',mustWork=TRUE)
  checked<-table1_check(source_file,n,p,tau,B,run_all,workers)
  if(is.null(output_file)) output_file<-file.path(dirname(source_file),'results1.xlsx')
  row1_require(length(output_file)==1L && is.character(output_file) &&
    dir.exists(dirname(output_file)), 'The output_file directory must already exist.')
  row1_require(file.access(dirname(output_file),2L)==0L, 'The Excel output directory is not writable.')
  cat('Configuration(s):',paste(checked$scenarios$setting,collapse=', '),'\n')
  cat('Repetitions per method/configuration:',B,'\n')
  print(checked$resources)
  if(check_only) { cat('Inputs and dependencies verified. No fits run or output written.\n'); return(invisible(checked)) }
  state<-list(identity=checked$identity,status='running',attempts=list(),resources=checked$resources)
  started<-proc.time()[['elapsed']]; started_utc<-format(Sys.time(),tz='UTC',usetz=TRUE)
  cluster<-NULL
  if(checked$resources$workers>1L) {
    cluster<-parallel::makePSOCKcluster(checked$resources$workers,outfile='')
    on.exit(parallel::stopCluster(cluster),add=TRUE)
    parallel::clusterCall(cluster,function(file,libraries){
      .libPaths(libraries)
      Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
      source(file,local=.GlobalEnv); TRUE
    },source_file,.libPaths())
  }
  for(setting in checked$scenarios$setting) {
    keys<-paste(setting,seq_len(B),sep='/')
    missing<-seq_len(B)
    cat('Running ',setting,': ',B,' repetitions per method.\n',sep='')
    config<-checked$configs[[setting]]
    if(is.null(cluster)) engines<-row1_engines(config) else parallel::clusterCall(cluster,function(config){
      assign('.table1_worker_engines',row1_engines(config),envir=.GlobalEnv); TRUE
    },config)
    waves<-split(missing,ceiling(seq_along(missing)/checked$resources$workers))
    for(ids in waves) {
      attempts<-if(is.null(cluster)) lapply(ids,table1_run_methods,engines=engines) else
        parallel::parLapplyLB(cluster,ids,table1_worker_run)
      for(j in seq_along(ids)) {
        for(i in 1:4) invisible(row1_validate(list(identity=checked$identity,row=attempts[[j]][[i]]),
          checked$identity,config[[i]],row1_methods[i],ids[j]))
        state$attempts[[paste(setting,ids[j],sep='/')]]<-attempts[[j]]
      }
      cat('Completed',sum(keys %in% names(state$attempts)),'/',B,'replicates for',setting,'\n')
    }
  }
  state$started_utc<-started_utc
  state$finished_utc<-format(Sys.time(),tz='UTC',usetz=TRUE)
  state$elapsed_seconds<-proc.time()[['elapsed']]-started
  table1_finish(state,output_file)
}

# ---- Excel layout and export ----

# The formatted Excel skeleton is ordinary, readable OOXML text.
# It is embedded here so no external spreadsheet template is required.
row1_excel_parts <- function() {
  list(
    "xl/workbook.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<x:workbook xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheets>
    <x:sheet xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" name="Table1" sheetId="1" r:id="R867087e81e614e16"/>
    <x:sheet xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" name="Diagnostics" sheetId="2" r:id="R335c5af9f57f4de4"/>
  </x:sheets>
</x:workbook>)---",
    "xl/styles.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<x:styleSheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:numFmts count="4">
    <x:numFmt numFmtId="200" formatCode="0.0"/>
    <x:numFmt numFmtId="201" formatCode="0.00"/>
    <x:numFmt numFmtId="202" formatCode="0"/>
    <x:numFmt numFmtId="203" formatCode="0.000000"/>
  </x:numFmts>
  <x:fonts count="3">
    <x:font>
      <x:sz val="11"/>
      <x:name val="Carlito"/>
    </x:font>
    <x:font>
      <x:sz val="11"/>
      <x:color rgb="FF000000"/>
      <x:name val="Times New Roman"/>
    </x:font>
    <x:font>
      <x:b/>
      <x:sz val="11"/>
      <x:color rgb="FF000000"/>
      <x:name val="Times New Roman"/>
    </x:font>
  </x:fonts>
  <x:fills count="2">
    <x:fill>
      <x:patternFill patternType="none"/>
    </x:fill>
    <x:fill>
      <x:patternFill patternType="gray125"/>
    </x:fill>
  </x:fills>
  <x:borders count="5">
    <x:border/>
    <x:border>
      <x:top style="medium">
        <x:color rgb="FF000000"/>
      </x:top>
    </x:border>
    <x:border>
      <x:bottom style="thin">
        <x:color rgb="FF000000"/>
      </x:bottom>
    </x:border>
    <x:border>
      <x:bottom style="medium">
        <x:color rgb="FF000000"/>
      </x:bottom>
    </x:border>
    <x:border>
      <x:top style="medium">
        <x:color rgb="FF000000"/>
      </x:top>
      <x:bottom style="thin">
        <x:color rgb="FF000000"/>
      </x:bottom>
    </x:border>
  </x:borders>
  <x:cellStyleXfs count="1">
    <x:xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </x:cellStyleXfs>
  <x:cellXfs count="20">
    <x:xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1"/>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="3" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="4" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="200" fontId="1" fillId="0" borderId="3" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="201" fontId="1" fillId="0" borderId="3" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="202" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="203" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="202" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="203" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
  </x:cellXfs>
  <x:cellStyles count="1">
    <x:cellStyle name="Normal" xfId="0"/>
  </x:cellStyles>
</x:styleSheet>)---",
    "xl/theme/theme1.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<a:theme xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" name="ChatGPT">
  <a:themeElements>
    <a:clrScheme name="ChatGPT">
      <a:dk1>
        <a:sysClr val="windowText" lastClr="000000"/>
      </a:dk1>
      <a:lt1>
        <a:sysClr val="window" lastClr="FFFFFF"/>
      </a:lt1>
      <a:dk2>
        <a:srgbClr val="0E2841"/>
      </a:dk2>
      <a:lt2>
        <a:srgbClr val="E8E8E8"/>
      </a:lt2>
      <a:accent1>
        <a:srgbClr val="156082"/>
      </a:accent1>
      <a:accent2>
        <a:srgbClr val="E97132"/>
      </a:accent2>
      <a:accent3>
        <a:srgbClr val="196B24"/>
      </a:accent3>
      <a:accent4>
        <a:srgbClr val="0F9ED5"/>
      </a:accent4>
      <a:accent5>
        <a:srgbClr val="A02B93"/>
      </a:accent5>
      <a:accent6>
        <a:srgbClr val="4EA72E"/>
      </a:accent6>
      <a:hlink>
        <a:srgbClr val="467886"/>
      </a:hlink>
      <a:folHlink>
        <a:srgbClr val="96607D"/>
      </a:folHlink>
    </a:clrScheme>
    <a:fontScheme name="Office">
      <a:majorFont>
        <a:latin typeface="Calibri Light"/>
        <a:ea typeface="Calibri Light"/>
        <a:cs typeface="Calibri Light"/>
      </a:majorFont>
      <a:minorFont>
        <a:latin typeface="Calibri"/>
        <a:ea typeface="Calibri"/>
        <a:cs typeface="Calibri"/>
      </a:minorFont>
    </a:fontScheme>
    <a:fmtScheme name="ChatGPT">
      <a:fillStyleLst>
        <a:solidFill>
          <a:schemeClr val="phClr"/>
        </a:solidFill>
        <a:gradFill>
          <a:gsLst>
            <a:gs pos="0">
              <a:schemeClr val="phClr">
                <a:tint val="67000"/>
                <a:lumMod val="110000"/>
                <a:satMod val="105000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="50000">
              <a:schemeClr val="phClr">
                <a:tint val="73000"/>
                <a:lumMod val="105000"/>
                <a:satMod val="103000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="100000">
              <a:schemeClr val="phClr">
                <a:tint val="81000"/>
                <a:lumMod val="105000"/>
                <a:satMod val="109000"/>
              </a:schemeClr>
            </a:gs>
          </a:gsLst>
          <a:lin ang="5400000" scaled="0"/>
        </a:gradFill>
        <a:gradFill>
          <a:gsLst>
            <a:gs pos="0">
              <a:schemeClr val="phClr">
                <a:tint val="94000"/>
                <a:lumMod val="102000"/>
                <a:satMod val="103000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="50000">
              <a:schemeClr val="phClr">
                <a:shade val="100000"/>
                <a:lumMod val="100000"/>
                <a:satMod val="110000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="100000">
              <a:schemeClr val="phClr">
                <a:shade val="78000"/>
                <a:lumMod val="99000"/>
                <a:satMod val="120000"/>
              </a:schemeClr>
            </a:gs>
          </a:gsLst>
          <a:lin ang="5400000" scaled="0"/>
        </a:gradFill>
      </a:fillStyleLst>
      <a:lnStyleLst>
        <a:ln w="12700">
          <a:solidFill>
            <a:schemeClr val="phClr"/>
          </a:solidFill>
          <a:prstDash val="solid"/>
        </a:ln>
        <a:ln w="19050">
          <a:solidFill>
            <a:schemeClr val="phClr"/>
          </a:solidFill>
          <a:prstDash val="solid"/>
        </a:ln>
        <a:ln w="25400">
          <a:solidFill>
            <a:schemeClr val="phClr"/>
          </a:solidFill>
          <a:prstDash val="solid"/>
        </a:ln>
      </a:lnStyleLst>
      <a:effectStyleLst>
        <a:effectStyle>
          <a:effectLst/>
        </a:effectStyle>
        <a:effectStyle>
          <a:effectLst/>
        </a:effectStyle>
        <a:effectStyle>
          <a:effectLst>
            <a:outerShdw blurRad="57150" dist="19050" dir="5400000">
              <a:srgbClr val="000000">
                <a:alpha val="63000"/>
              </a:srgbClr>
            </a:outerShdw>
          </a:effectLst>
        </a:effectStyle>
      </a:effectStyleLst>
      <a:bgFillStyleLst>
        <a:solidFill>
          <a:schemeClr val="phClr"/>
        </a:solidFill>
        <a:solidFill>
          <a:schemeClr val="phClr">
            <a:tint val="95000"/>
            <a:satMod val="170000"/>
          </a:schemeClr>
        </a:solidFill>
        <a:gradFill>
          <a:gsLst>
            <a:gs pos="0">
              <a:schemeClr val="phClr">
                <a:tint val="93000"/>
                <a:shade val="98000"/>
                <a:lumMod val="102000"/>
                <a:satMod val="150000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="50000">
              <a:schemeClr val="phClr">
                <a:tint val="98000"/>
                <a:shade val="90000"/>
                <a:lumMod val="103000"/>
                <a:satMod val="130000"/>
              </a:schemeClr>
            </a:gs>
            <a:gs pos="100000">
              <a:schemeClr val="phClr">
                <a:shade val="63000"/>
                <a:satMod val="120000"/>
              </a:schemeClr>
            </a:gs>
          </a:gsLst>
          <a:lin ang="5400000" scaled="0"/>
        </a:gradFill>
      </a:bgFillStyleLst>
    </a:fmtScheme>
  </a:themeElements>
</a:theme>)---",
    "xl/sharedStrings.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<x:sst xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main"/>)---",
    "xl/worksheets/sheet1.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<x:worksheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheetViews>
    <x:sheetView showGridLines="0" workbookViewId="0"/>
  </x:sheetViews>
  <x:sheetFormatPr defaultRowHeight="15"/>
  <x:cols>
    <x:col min="1" max="1" width="14" hidden="0" customWidth="1"/>
    <x:col min="2" max="2" width="6" hidden="0" customWidth="1"/>
    <x:col min="3" max="3" width="12" hidden="0" customWidth="1"/>
    <x:col min="4" max="4" width="10" hidden="0" customWidth="1"/>
    <x:col min="5" max="5" width="12" hidden="0" customWidth="1"/>
    <x:col min="6" max="6" width="10" hidden="0" customWidth="1"/>
    <x:col min="7" max="7" width="10" hidden="0" customWidth="1"/>
    <x:col min="8" max="8" width="10" hidden="0" customWidth="1"/>
    <x:col min="9" max="9" width="10" hidden="0" customWidth="1"/>
    <x:col min="10" max="10" width="10" hidden="0" customWidth="1"/>
    <x:col min="11" max="11" width="10" hidden="0" customWidth="1"/>
    <x:col min="12" max="12" width="10" hidden="0" customWidth="1"/>
    <x:col min="13" max="13" width="10" hidden="0" customWidth="1"/>
    <x:col min="14" max="14" width="10" hidden="0" customWidth="1"/>
    <x:col min="15" max="15" width="10" hidden="0" customWidth="1"/>
    <x:col min="16" max="16" width="10" hidden="0" customWidth="1"/>
    <x:col min="17" max="17" width="10" hidden="0" customWidth="1"/>
  </x:cols>
  <x:sheetData>
    <x:row r="1" ht="25" customHeight="1">
      <x:c r="A1" s="5"/>
      <x:c r="B1" s="5"/>
      <x:c r="C1" s="5"/>
      <x:c r="D1" s="9" t="str">
        <x:v>Coverage Rate</x:v>
      </x:c>
      <x:c r="E1" s="9" t="str">
        <x:v>Coverage Rate</x:v>
      </x:c>
      <x:c r="F1" s="9" t="str">
        <x:v>Coverage Rate</x:v>
      </x:c>
      <x:c r="G1" s="9" t="str">
        <x:v>Coverage Rate</x:v>
      </x:c>
      <x:c r="H1" s="9" t="str">
        <x:v>Length</x:v>
      </x:c>
      <x:c r="I1" s="9" t="str">
        <x:v>Length</x:v>
      </x:c>
      <x:c r="J1" s="9" t="str">
        <x:v>Rejection Rate</x:v>
      </x:c>
      <x:c r="K1" s="9" t="str">
        <x:v>Rejection Rate</x:v>
      </x:c>
      <x:c r="L1" s="9" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="M1" s="9" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="N1" s="9" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="O1" s="9" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="P1" s="9" t="str">
        <x:v>Deb</x:v>
      </x:c>
      <x:c r="Q1" s="9" t="str">
        <x:v>Deb</x:v>
      </x:c>
    </x:row>
    <x:row r="2" ht="25" customHeight="1">
      <x:c r="A2" s="6" t="str">
        <x:v>(n&#8321;,n&#8322;)</x:v>
      </x:c>
      <x:c r="B2" s="6" t="str">
        <x:v>&#964;</x:v>
      </x:c>
      <x:c r="C2" s="6" t="str">
        <x:v>&#916;&#964;,new</x:v>
      </x:c>
      <x:c r="D2" s="6" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="E2" s="6" t="str">
        <x:v>IQTE-SC</x:v>
      </x:c>
      <x:c r="F2" s="6" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="G2" s="6" t="str">
        <x:v>Deb</x:v>
      </x:c>
      <x:c r="H2" s="6" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="I2" s="6" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="J2" s="6" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="K2" s="6" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="L2" s="6" t="str">
        <x:v>Bias</x:v>
      </x:c>
      <x:c r="M2" s="6" t="str">
        <x:v>SE</x:v>
      </x:c>
      <x:c r="N2" s="6" t="str">
        <x:v>Bias</x:v>
      </x:c>
      <x:c r="O2" s="6" t="str">
        <x:v>SE</x:v>
      </x:c>
      <x:c r="P2" s="6" t="str">
        <x:v>Bias</x:v>
      </x:c>
      <x:c r="Q2" s="6" t="str">
        <x:v>SE</x:v>
      </x:c>
    </x:row>
    <x:row r="3" ht="25" customHeight="1">
      <x:c r="A3" s="7" t="str">
        <x:v>(300,300)</x:v>
      </x:c>
      <x:c r="B3" s="10" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C3" s="7" t="str">
        <x:v>&#8804; 0</x:v>
      </x:c>
      <x:c r="D3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="F3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="G3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="H3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="I3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="J3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="K3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="L3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="M3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="N3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="O3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="P3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="Q3" s="11" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
  </x:sheetData>
  <x:mergeCells>
    <x:mergeCell ref="D1:G1"/>
    <x:mergeCell ref="H1:I1"/>
    <x:mergeCell ref="J1:K1"/>
    <x:mergeCell ref="L1:M1"/>
    <x:mergeCell ref="N1:O1"/>
    <x:mergeCell ref="P1:Q1"/>
  </x:mergeCells>
  <x:pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/>
</x:worksheet>)---",
    "xl/worksheets/sheet2.xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<x:worksheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheetViews>
    <x:sheetView showGridLines="0" workbookViewId="0"/>
  </x:sheetViews>
  <x:sheetFormatPr defaultRowHeight="15"/>
  <x:cols>
    <x:col min="1" max="1" width="17" hidden="0" customWidth="1"/>
    <x:col min="2" max="2" width="17" hidden="0" customWidth="1"/>
    <x:col min="3" max="3" width="17" hidden="0" customWidth="1"/>
    <x:col min="4" max="4" width="17" hidden="0" customWidth="1"/>
    <x:col min="5" max="5" width="17" hidden="0" customWidth="1"/>
    <x:col min="6" max="6" width="17" hidden="0" customWidth="1"/>
    <x:col min="7" max="7" width="17" hidden="0" customWidth="1"/>
    <x:col min="8" max="8" width="17" hidden="0" customWidth="1"/>
    <x:col min="9" max="9" width="17" hidden="0" customWidth="1"/>
    <x:col min="10" max="10" width="17" hidden="0" customWidth="1"/>
  </x:cols>
  <x:sheetData>
    <x:row r="1" ht="24" customHeight="1">
      <x:c r="A1" s="9" t="str">
        <x:v>Method</x:v>
      </x:c>
      <x:c r="B1" s="9" t="str">
        <x:v>Attempted</x:v>
      </x:c>
      <x:c r="C1" s="9" t="str">
        <x:v>Successful</x:v>
      </x:c>
      <x:c r="D1" s="9" t="str">
        <x:v>Failed</x:v>
      </x:c>
      <x:c r="E1" s="9" t="str">
        <x:v>Coverage</x:v>
      </x:c>
      <x:c r="F1" s="9" t="str">
        <x:v>Length</x:v>
      </x:c>
      <x:c r="G1" s="9" t="str">
        <x:v>Rejection Rate</x:v>
      </x:c>
      <x:c r="H1" s="9" t="str">
        <x:v>Bias</x:v>
      </x:c>
      <x:c r="I1" s="9" t="str">
        <x:v>SE</x:v>
      </x:c>
      <x:c r="J1" s="9" t="str">
        <x:v>Coverage MCSE</x:v>
      </x:c>
    </x:row>
    <x:row r="2" ht="24" customHeight="1">
      <x:c r="A2" s="4" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="B2" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="C2" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D2" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="F2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="G2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="H2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="I2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="J2" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="3" ht="24" customHeight="1">
      <x:c r="A3" s="4" t="str">
        <x:v>IQTE-SC</x:v>
      </x:c>
      <x:c r="B3" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="C3" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D3" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="F3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="G3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="H3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="I3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="J3" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="4" ht="24" customHeight="1">
      <x:c r="A4" s="4" t="str">
        <x:v>RS</x:v>
      </x:c>
      <x:c r="B4" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="C4" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D4" s="13" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="F4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="G4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="H4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="I4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="J4" s="14" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="5" ht="24" customHeight="1">
      <x:c r="A5" s="6" t="str">
        <x:v>Deb</x:v>
      </x:c>
      <x:c r="B5" s="15" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="C5" s="15" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D5" s="15" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="F5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="G5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="H5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="I5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="J5" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="6" ht="24" customHeight="1">
      <x:c r="A6" s="4"/>
      <x:c r="B6" s="4"/>
      <x:c r="C6" s="4"/>
      <x:c r="D6" s="4"/>
      <x:c r="E6" s="4"/>
      <x:c r="F6" s="4"/>
      <x:c r="G6" s="4"/>
      <x:c r="H6" s="4"/>
      <x:c r="I6" s="4"/>
      <x:c r="J6" s="4"/>
    </x:row>
    <x:row r="7" ht="24" customHeight="1">
      <x:c r="A7" s="17" t="str">
        <x:v>Pending: simulation results have not yet been written.</x:v>
      </x:c>
      <x:c r="B7" s="17"/>
      <x:c r="C7" s="17"/>
      <x:c r="D7" s="17"/>
      <x:c r="E7" s="17"/>
      <x:c r="F7" s="17"/>
      <x:c r="G7" s="17"/>
      <x:c r="H7" s="17"/>
      <x:c r="I7" s="17"/>
      <x:c r="J7" s="17"/>
    </x:row>
    <x:row r="8" ht="24" customHeight="1">
      <x:c r="A8" s="4"/>
      <x:c r="B8" s="4"/>
      <x:c r="C8" s="4"/>
      <x:c r="D8" s="4"/>
      <x:c r="E8" s="4"/>
      <x:c r="F8" s="4"/>
      <x:c r="G8" s="4"/>
      <x:c r="H8" s="4"/>
      <x:c r="I8" s="4"/>
      <x:c r="J8" s="4"/>
    </x:row>
    <x:row r="9" ht="24" customHeight="1">
      <x:c r="A9" s="18" t="str">
        <x:v>Metric definitions and run diagnostics</x:v>
      </x:c>
      <x:c r="B9" s="18"/>
      <x:c r="C9" s="18"/>
      <x:c r="D9" s="18"/>
      <x:c r="E9" s="18"/>
      <x:c r="F9" s="18"/>
      <x:c r="G9" s="18"/>
      <x:c r="H9" s="18"/>
      <x:c r="I9" s="18"/>
      <x:c r="J9" s="18"/>
    </x:row>
    <x:row r="10" ht="24" customHeight="1">
      <x:c r="A10" s="17" t="str">
        <x:v>Values in Table1 display two decimal places; this sheet retains additional precision.</x:v>
      </x:c>
      <x:c r="B10" s="17"/>
      <x:c r="C10" s="17"/>
      <x:c r="D10" s="17"/>
      <x:c r="E10" s="17"/>
      <x:c r="F10" s="17"/>
      <x:c r="G10" s="17"/>
      <x:c r="H10" s="17"/>
      <x:c r="I10" s="17"/>
      <x:c r="J10" s="17"/>
    </x:row>
    <x:row r="11" ht="24" customHeight="1">
      <x:c r="A11" s="4"/>
      <x:c r="B11" s="4"/>
      <x:c r="C11" s="4"/>
      <x:c r="D11" s="4"/>
      <x:c r="E11" s="4"/>
      <x:c r="F11" s="4"/>
      <x:c r="G11" s="4"/>
      <x:c r="H11" s="4"/>
      <x:c r="I11" s="4"/>
      <x:c r="J11" s="4"/>
    </x:row>
    <x:row r="12" ht="24" customHeight="1">
      <x:c r="A12" s="19" t="str">
        <x:v>Diagnostic details</x:v>
      </x:c>
      <x:c r="B12" s="19"/>
      <x:c r="C12" s="19"/>
      <x:c r="D12" s="19"/>
      <x:c r="E12" s="19"/>
      <x:c r="F12" s="19"/>
      <x:c r="G12" s="19"/>
      <x:c r="H12" s="19"/>
      <x:c r="I12" s="19"/>
      <x:c r="J12" s="19"/>
    </x:row>
    <x:row r="13" ht="24" customHeight="1">
      <x:c r="A13" s="17" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="B13" s="17" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="C13" s="17"/>
      <x:c r="D13" s="17"/>
      <x:c r="E13" s="17"/>
      <x:c r="F13" s="17"/>
      <x:c r="G13" s="17"/>
      <x:c r="H13" s="17"/>
      <x:c r="I13" s="17"/>
      <x:c r="J13" s="17"/>
    </x:row>
  </x:sheetData>
  <x:mergeCells>
    <x:mergeCell ref="A7:J7"/>
    <x:mergeCell ref="A9:J9"/>
    <x:mergeCell ref="A10:J10"/>
    <x:mergeCell ref="A12:J12"/>
  </x:mergeCells>
  <x:pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/>
</x:worksheet>)---",
    "_rels/.rels" = r"---(<?xml version="1.0" encoding="utf-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="/xl/workbook.xml" Id="Rd8b007b64b18482f"/>
</Relationships>)---",
    "xl/_rels/workbook.xml.rels" = r"---(<?xml version="1.0" encoding="utf-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="/xl/styles.xml" Id="Reae5ff5d766b404e"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="/xl/theme/theme1.xml" Id="Rd9bc6fef89644a48"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/sharedStrings" Target="/xl/sharedStrings.xml" Id="R74532192ed1d4281"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="/xl/worksheets/sheet1.xml" Id="R867087e81e614e16"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="/xl/worksheets/sheet2.xml" Id="R335c5af9f57f4de4"/>
</Relationships>)---",
    "[Content_Types].xml" = r"---(<?xml version="1.0" encoding="utf-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
  <Override PartName="/xl/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>
  <Override PartName="/xl/sharedStrings.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
</Types>)---"
  )
}

# Write a standard ZIP archive in base R. The small XML entries use ZIP's
# uncompressed storage mode, eliminating platform-specific executables/packages.
# The public interface matches utils::zip's relevant inputs and returns zero.
# CRC32 is represented by two 16-bit halves to avoid R's signed-NA integer value.
row1_zip <- function(archive, files, workdir) {
  stopifnot(is.character(files), length(files) > 0L, !anyDuplicated(files))
  if (length(files) > 65535L || any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$))", files)))
    stop("Unsupported Excel ZIP entries.", call. = FALSE)
  xor32 <- function(a, b) {
    bitwXor(as.integer(a %% 65536), as.integer(b %% 65536)) +
      65536 * bitwXor(as.integer(floor(a / 65536)), as.integer(floor(b / 65536)))
  }
  table <- vapply(0:255, function(x) {
    for (i in 1:8) x <- if (x %% 2) xor32(floor(x / 2), 3988292384) else floor(x / 2)
    x
  }, numeric(1))
  crc32 <- function(bytes) {
    crc <- 4294967295
    for (byte in as.integer(bytes)) {
      j <- bitwXor(as.integer(crc %% 256), byte) + 1L
      crc <- xor32(floor(crc / 256), table[j])
    }
    4294967295 - crc
  }
  little <- function(value, width) {
    if (!is.finite(value) || value < 0 || value >= 256^width)
      stop("Excel ZIP entry exceeds the supported size.", call. = FALSE)
    as.raw(floor(value / 256^(seq_len(width) - 1L)) %% 256)
  }
  raw_parts <- lapply(files, function(name) {
    path <- file.path(workdir, name)
    size <- file.info(path)$size
    if (is.na(size) || size >= 4294967296) stop("Missing or oversized Excel XML entry.", call. = FALSE)
    readBin(path, what = "raw", n = size)
  })
  central <- vector("list", length(files))
  stream <- file(archive, open = "wb")
  on.exit(close(stream), add = TRUE)
  offset <- 0
  for (i in seq_along(files)) {
    name <- charToRaw(enc2utf8(gsub("\\\\", "/", files[i])))
    body <- raw_parts[[i]]
    size <- length(body)
    crc <- crc32(body)
    # UTF-8 names, no compression, reproducible DOS date 1980-01-01 at 00:00.
    shared <- c(little(2048, 2L), little(0, 2L), little(0, 2L), little(33, 2L),
                little(crc, 4L), little(size, 4L), little(size, 4L))
    local <- c(little(67324752, 4L), little(20, 2L), shared,
               little(length(name), 2L), little(0, 2L), name)
    writeBin(local, stream)
    writeBin(body, stream)
    central[[i]] <- c(little(33639248, 4L), little(20, 2L), little(20, 2L), shared,
                      little(length(name), 2L), little(0, 2L), little(0, 2L),
                      little(0, 2L), little(0, 2L), little(0, 4L), little(offset, 4L), name)
    offset <- offset + length(local) + size
  }
  directory <- do.call(c, central)
  writeBin(directory, stream)
  writeBin(c(little(101010256, 4L), little(0, 2L), little(0, 2L),
             little(length(files), 2L), little(length(files), 2L),
             little(length(directory), 4L), little(offset, 4L), little(0, 2L)), stream)
  invisible(0L)
}

# Export one Table 1 row per setting, in the order supplied in summary.
# Required summary columns: setting, n1, n2, tau, true_delta, method, coverage,
# length, rejection_rate, bias, se, n_attempted, n_success, n_failed.
# Each setting must have exactly one row for each of the four methods.
# coverage_MCSE is optional; diagnostics is a named list or two-column data.frame.
# Values keep their full precision; Table1 displays metrics with two decimals.
row1_write_excel <- function(summary, diagnostics, file) {
  check <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
  required <- c("setting", "n1", "n2", "tau", "true_delta", "method", "coverage",
                "length", "rejection_rate", "bias", "se", "n_attempted", "n_success", "n_failed")
  check(is.data.frame(summary) && all(required %in% names(summary)), "Excel summary is missing required columns.")
  methods <- c("IQTE", "IQTE-SC", "RS", "Deb")
  check(nrow(summary) > 0L && !anyNA(summary$setting), "Excel summary has no valid settings.")
  numeric_columns <- setdiff(required, c("method", "setting"))
  check(all(vapply(summary[numeric_columns], is.numeric, logical(1))), "Excel metrics must be numeric.")
  counts <- as.matrix(summary[c("n_attempted", "n_success", "n_failed")])
  check(all(is.finite(counts) & counts >= 0 & counts == floor(counts)) &&
          all(summary$n_attempted == summary$n_success + summary$n_failed), "Excel counts do not reconcile.")
  settings <- unique(as.character(summary$setting))
  blocks <- lapply(settings, function(setting) {
    s <- summary[as.character(summary$setting) == setting, , drop = FALSE]
    check(nrow(s) == 4L && !anyDuplicated(s$method) && setequal(as.character(s$method), methods),
          paste("Excel setting requires exactly four methods:", setting))
    s <- s[match(methods, s$method), , drop = FALSE]
    config <- s[c("n1", "n2", "tau", "true_delta")]
    check(all(is.finite(as.matrix(config))) && all(s$n1 > 0 & s$n2 > 0 & s$tau > 0 & s$tau < 1),
          "Invalid Excel simulation configuration.")
    check(all(vapply(config, function(x) max(abs(x - x[1L])) <= 64 * .Machine$double.eps * max(1, abs(x[1L])), logical(1))),
          "Inconsistent configuration within an Excel setting.")
    s
  })
  if (!dir.exists(dirname(file))) dir.create(dirname(file), recursive = TRUE)
  check(dir.exists(dirname(file)), "Cannot create Excel output directory.")
  file <- file.path(normalizePath(dirname(file), winslash = "/", mustWork = TRUE), basename(file))
  work <- tempfile("table1-excel-")
  check(dir.create(work), "Cannot create temporary Excel directory.")
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  parts <- row1_excel_parts()
  normalize_xml <- function(xml) {
    xml <- gsub('xmlns:x=', 'xmlns=', xml, fixed = TRUE)
    xml <- gsub('(<\\/?)(x:)', '\\1', xml, perl = TRUE)
    gsub('>\\s+<', '><', xml, perl = TRUE)
  }
  sheets <- lapply(parts[c("xl/worksheets/sheet1.xml", "xl/worksheets/sheet2.xml")], normalize_xml)
  escape <- function(value) {
    value <- enc2utf8(as.character(value))
    value <- gsub("[\x01-\x08\x0B\x0C\x0E-\x1F]", "", value, perl = TRUE)
    for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"), c('"', "&quot;")))
      value <- gsub(pair[1L], pair[2L], value, fixed = TRUE)
    value
  }
  cell <- function(ref, value, style) {
    prefix <- paste0('<c r="', ref, '" s="', style, '"')
    if (length(value) != 1L || is.na(value) || (is.numeric(value) && !is.finite(value))) value <- "n.a."
    if (is.numeric(value)) return(paste0(prefix, '><v>', format(value, digits = 17L, scientific = TRUE,
      trim = TRUE, decimal.mark = "."), '</v></c>'))
    paste0(prefix, ' t="inlineStr"><is><t xml:space="preserve">', escape(substr(value, 1L, 32767L)), '</t></is></c>')
  }
  row <- function(index, values, styles, height = 25) {
    paste0('<row r="', index, '" ht="', height, '" customHeight="1">',
           paste(vapply(seq_along(values), function(j) cell(paste0(LETTERS[j], index), values[[j]], styles[j]), character(1)), collapse = ""), '</row>')
  }
  get_row <- function(xml, index) regmatches(xml, regexpr(paste0('<row\\b[^>]*\\br="', index, '"[^>]*>.*?</row>'), xml, perl = TRUE))
  replace_block <- function(xml, tag, body) {
    loc <- regexpr(paste0('<', tag, '\\b[^>]*>.*?</', tag, '>'), xml, perl = TRUE)
    check(loc[1L] > 0L, paste("Embedded Excel element missing:", tag))
    regmatches(xml, loc) <- paste0('<', tag, '>', body, '</', tag, '>')
    xml
  }
  # Preserve the original 20 styles. Additional body styles have no bottom rule;
  # only the final scenario row retains the manuscript table's bottom rule.
  styles <- normalize_xml(parts[["xl/styles.xml"]])
  block <- regmatches(styles, regexpr('<cellXfs\\b[^>]*>.*?</cellXfs>', styles, perl = TRUE))
  xfs <- regmatches(block, gregexpr('<xf\\b[^>]*?(?:/>|>.*?</xf>)', block, perl = TRUE))[[1L]]
  check(length(xfs) == 20L, "Embedded Excel styles have changed.")
  appended <- vapply(xfs[c(11L, 12L)], function(x) sub('borderId="3"', 'borderId="0"', x, fixed = TRUE), character(1))
  styles <- sub('<cellXfs count="20">', '<cellXfs count="22">', styles, fixed = TRUE)
  styles <- sub('</cellXfs>', paste0(paste(appended, collapse = ""), '</cellXfs>'), styles, fixed = TRUE)
  parts[["xl/styles.xml"]] <- styles
  rows <- c(get_row(sheets[[1L]], 1L), get_row(sheets[[1L]], 2L))
  for (i in seq_along(blocks)) {
    s <- blocks[[i]]
    metrics <- c(s$coverage, s$length[c(1L, 3L)], s$rejection_rate[c(1L, 3L)],
                 as.vector(t(as.matrix(s[c(1L, 3L, 4L), c("bias", "se")]))))
    label <- if (s$true_delta[1L] <= 0) "\u2264 0" else "> 0"
    values <- c(list(sprintf("(%d,%d)", s$n1[1L], s$n2[1L]), s$tau[1L], label), as.list(metrics))
    fmt <- if (i == length(blocks)) c(7L, 10L, 7L, rep(11L, 14L)) else c(4L, 20L, 4L, rep(21L, 14L))
    rows <- c(rows, row(i + 2L, values, fmt))
  }
  parts[["xl/worksheets/sheet1.xml"]] <- replace_block(sheets[[1L]], "sheetData", paste(rows, collapse = ""))
  # Diagnostics use the same ten columns and fonts as the established report.
  # When multiple settings are requested, each gets a labeled four-method block.
  diag_rows <- character()
  merges <- character()
  r <- 1L
  merged_row <- function(index, text, style = 17L, height = 24L) {
    paste0('<row r="', index, '" ht="', height, '" customHeight="1">', cell(paste0("A", index), text, style), '</row>')
  }
  for (i in seq_along(blocks)) {
    s <- blocks[[i]]
    if (length(blocks) > 1L) {
      title <- sprintf("%s: n=(%d,%d), tau=%.1f", settings[i], s$n1[1L], s$n2[1L], s$tau[1L])
      diag_rows <- c(diag_rows, merged_row(r, title, 18L))
      merges <- c(merges, sprintf("A%d:J%d", r, r)); r <- r + 1L
    }
    headers <- c("Method", "Attempted", "Successful", "Failed", "Coverage", "Length", "Rejection Rate", "Bias", "SE", "Coverage MCSE")
    diag_rows <- c(diag_rows, row(r, as.list(headers), rep(9L, 10L), 24L)); r <- r + 1L
    for (j in 1:4) {
      mcse <- if ("coverage_MCSE" %in% names(s)) s$coverage_MCSE[j] else NA_real_
      values <- c(list(methods[j]), as.list(s[j, c("n_attempted", "n_success", "n_failed", "coverage", "length", "rejection_rate", "bias", "se")]), list(mcse))
      fmt <- if (j == 4L) c(6L, rep(15L, 3L), rep(16L, 6L)) else c(4L, rep(13L, 3L), rep(14L, 6L))
      diag_rows <- c(diag_rows, row(r, values, fmt, 24L)); r <- r + 1L
    }
    r <- r + 1L
  }
  status <- if (all(summary$n_failed == 0L)) "No numerical failures in the completed attempts." else
    "Numerical failures occurred; consult attempted, successful and failed counts above."
  texts <- list(status, "", "Metric definitions and run diagnostics",
                "Values in Table1 display two decimal places; this sheet retains additional precision.", "", "Diagnostic details")
  text_styles <- c(17L, 4L, 18L, 17L, 4L, 19L)
  for (i in seq_along(texts)) {
    diag_rows <- c(diag_rows, merged_row(r, texts[[i]], text_styles[i]))
    merges <- c(merges, sprintf("A%d:J%d", r, r)); r <- r + 1L
  }
  if (is.data.frame(diagnostics)) {
    check(ncol(diagnostics) == 2L, "Excel diagnostics require two columns.")
    keys <- as.character(diagnostics[[1L]]); values <- as.list(diagnostics[[2L]])
  } else {
    check(is.list(diagnostics) || is.atomic(diagnostics), "Invalid Excel diagnostics.")
    keys <- names(diagnostics); values <- as.list(diagnostics)
    check(length(keys) == length(values), "Excel diagnostics require names.")
  }
  if (!length(values)) { keys <- "Run diagnostics"; values <- list("Completed attempts and successful estimates are reported above.") }
  for (i in seq_along(values)) {
    text <- paste0(keys[i], ": ", paste(as.character(values[[i]]), collapse = ", "))
    diag_rows <- c(diag_rows, merged_row(r, text))
    merges <- c(merges, sprintf("A%d:J%d", r, r)); r <- r + 1L
  }
  diagnostic <- replace_block(sheets[[2L]], "sheetData", paste(diag_rows, collapse = ""))
  diagnostic <- replace_block(diagnostic, "mergeCells", paste0('<mergeCell ref="', merges, '"/>', collapse = ""))
  parts[["xl/worksheets/sheet2.xml"]] <- diagnostic
  for (name in names(parts)) {
    dest <- file.path(work, name)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    writeLines(enc2utf8(parts[[name]]), dest, useBytes = TRUE)
  }
  temporary <- tempfile("table1-result-", fileext = ".xlsx")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  result <- row1_zip(temporary, names(parts), work)
  check(identical(result, 0L) && file.exists(temporary), "Excel ZIP creation failed.")
  check(setequal(utils::unzip(temporary, list = TRUE)$Name, names(parts)), "Excel ZIP member check failed.")
  check(file.copy(temporary, file, overwrite = TRUE), "Cannot write Excel output.")
  invisible(file)
}

# ---- Saved inputs: construction, earlier tuning and reproducibility ----
# These objects have different origins: n/p/tau and seeds define the experiment;
# loading is the output of a random construction; support indices are outputs
# of pilot variable selection; retained tuning coefficients come from earlier
# experiments. These coefficients are not the full set of IQTE tuning parameters.
# Saving the construction and selection outputs preserves the same replication
# inputs without repeating their setup or the earlier searches for those coefficients.
# Loading and pilot supports are fixed before the Monte Carlo samples are drawn.
# This reproduces inference conditional on these inputs; it does not rerun pilot
# selection in each repetition. The IQTE BIC search still runs in every repetition.
# Everything is embedded below, so no external parameter or pilot file is read.

#' Return the previously generated loading, common to all nine settings.
#' @return Numeric vector of length 600, including the intercept coordinate.
#' @details The archived make_loading_constrained_rand() construction used
#' set.seed(2025), p=600, lambda=sqrt(log(600)/900), inflate=.001 and max_pass=3.
#' It combines the specified leading coordinates with a generated random tail.
#' The values below store that construction's output, rather than drawing a new
#' loading at each startup. This preserves the loading across replication runs.
#' The saved three-pass output is used as is, without additional normalization;
#' it is not a claim that the construction's target inequality was satisfied.
table1_loading <- function() {
  c(
    0.75, 1.25, -1.5, 1.05, 0, 0,
    0, 0, 0, 0, 0, -1.7550540485688484,
    -0.50839429228793609, 0.79741859631212442, 1.0661621129449761, -0.40483842514646345, -0.17213550121328205, 0.48230188702932841,
    -1.3126940281830659, 2.4290192087108844, -0.4278465704011119, 0.7639223322139419, 2.8527814484725735, 0.74037575288247304,
    -0.24398191063389152, -1.3013519889059453, -0.91780025510122765, 0.18810595966303437, -0.5368850282350599, 0.82038702671146579,
    -1.025757593438084, 1.8198705530795041, -1.2704175149808412, 0.61035377753781184, -0.69758695708903895, -1.2658154105962403,
    0.47659449714669649, -1.4817611670208106, 0.96801968645720804, 0.97146876955315198, 1.2731269700008196, 1.4622684817913547,
    -0.63326240405072898, -0.4318414131978589, -1.5291517841184565, 1.1332637650115163, -0.61044640063742495, 0.30374642549176845,
    0.94760076100568069, 0.53553711720076935, 0.51252627610464285, -1.2280092855033222, -0.33479562251792855, 1.0880715239951786,
    0.45080478927536521, 1.0671911552865347, 0.72143402840230808, -0.90103812375352488, -0.73922934849010336, -0.1677765306982287,
    0.65106319846855687, 0.6763532655317529, 0.51784061403488357, 1.3730624131459765, -1.1476841267603139, -2.4506984911200367,
    -0.94268379002209346, -0.48595300321928842, 1.7168642836946686, -0.51015802963684131, -0.18847963481615526, -0.84789876041041634,
    -0.89438488468924848, -2.3170196440002586, -0.56852518819703757, 0.99737988257426302, -0.59945781261317355, 1.509649164302912,
    -0.78299449739671612, -0.72653970401028489, -1.1208930648228135, 1.4700430674220286, 0.40855056761391939, -1.0612418879989869,
    -0.23968878910931568, -0.13372296461814789, 1.3041761950704263, -0.99206911183926738, -1.0485833169011478, 1.0086386982104507,
    0.67638303673262823, -0.94725078139366969, 1.7160668884722983, 0.28853974134564636, -0.50309916595713244, -1.0526811350278473,
    -1.8371407555293913, -1.4963547893691789, -0.87760192685818317, 0.4058227504769415, 0.71547656784537228, -0.40010215399831345,
    1.0423577505479296, 0.35851650751471154, -1.3272372276578825, -0.17503937529526206, -1.2614577031513525, 1.5006749267029722,
    0.40058985675029912, 1.2242002397395504, -1.198135140253821, -0.52273466953172854, -0.38924251010220784, -1.90434544865418,
    -0.35430871151053894, 1.1616344988902467, -1.4956420702269355, -0.19885989928233852, -0.41855700519219441, -0.47981223672338824,
    -0.67715611125887165, -0.87175448211071904, -0.517579348056323, -1.3893834840570169, 0.48414868046512083, -0.19220619075294515,
    -1.3790556993331489, -0.21904723013135932, -1.732127060812422, -0.36783356846820903, 0.87074568039255407, -0.20848535493865983,
    -0.78354523848125168, -1.3502323037115511, -1.0157997828192964, 1.5621976366810475, -1.0101307507484896, -0.28036586424347321,
    -1.0392489029800482, 0.93804860298989889, -0.72197011796248278, -1.915875363860615, 0.93526769945310784, 0.6831246635126702,
    -0.41024029012709518, -0.65731466844027475, -1.264175106430077, 1.0207523587098628, 0.50373741289101104, 0.18689132668019032,
    -0.52862995327509832, -0.299483285735067, -0.43426059579769605, -1.1944736860960776, -0.39750304970421824, 1.0767149929366013,
    0.69640270964529505, 1.1254237715964881, 0.62610478604793252, 1.5452661149905869, 0.41484037820139175, 1.9072544789815193,
    -0.24411300331371549, -0.23988945167870479, -0.90697605163830175, -1.7073975958291119, 0.36918319608130545, -0.42066748738609683,
    -1.7258197993948126, 0.93379406403743681, 1.0568736972269566, 1.0063998881260889, 0.35480405409483529, 0.98669795057497311,
    2.2500468128943871, 1.1938690393574716, -0.68029526361539117, 0.91478535432224839, -1.8065215357103617, -1.0206478150714617,
    0.55304747659666886, 0.89923705604468962, 1.4425273415280808, 0.66341093555018738, -1.5176349904938913, -1.0704581565123932,
    0.64294347707030475, 0.51143198753250063, 0.8936705376247368, -0.48626576092720791, 0.51921375503524836, 0.74176808478299172,
    1.0137454079817241, 0.48241262502262716, 0.40075541434664608, 0.63191113910690544, 1.2401554985456082, 1.373271846209998,
    0.56589894930779439, 0.29234866550037347, -0.37781808559033242, -2.8492429354844981, -0.77620024977893931, -0.32348544624897246,
    -0.30433028740385676, -1.015406955089367, -1.8208304316678021, 1.2287597264498202, -1.1922010871546949, 0.88794210450647515,
    1.1576476924169854, -0.30874540420245666, 1.1657779734313065, -0.73994707180419994, 0.4090755677546703, 1.2108910733642313,
    0.65126213961453716, 0.5920397916928456, -0.30952345771357564, 0.91744058037009346, 0.26745989869199016, -0.4138679460448787,
    0.36619816667668464, 0.26309925751194235, -0.56750288141514804, 0.39450982378735011, -0.93580771907459814, 0.40773331136527619,
    -0.30031705951585191, -0.40707654393950232, 0.61592122490098156, -2.2347361559604995, 0.68475603395838058, -0.73835194963343231,
    -1.0833726806391275, -0.80327229501706132, -1.2994791016365106, 0.74643071438955466, 0.4807848029061238, 0.62427051108265452,
    0.36846167200941321, -0.48028349468683934, 1.5011002625925023, -0.4780389335209157, -0.87564254182404688, -0.50658989606501903,
    0.86183714470138162, 0.48689973199177988, -1.8148494777220165, 1.8862319591523127, 0.72630574035742868, 0.63193511335252439,
    0.57113237042008391, 0.93866052654307064, -0.51105495534461842, 2.1040777795391161, -0.64495897736242092, 0.46645113124557441,
    0.60851727678127665, 1.6035299838054644, -0.38884714706025536, 0.34402059705816534, -0.64332247060131709, -2.6241685626694089,
    -1.2942688062384609, 2.489616837391698, 1.2867586470239936, -0.44996981821348525, 1.0134834918741187, 0.35275389467503904,
    -0.4257842191270782, 0.27726336942544755, -0.62305387631135623, 0.88132806969231969, -1.3831190256853958, -0.39416976246898938,
    0.37388111914187994, 0.9373232747106226, 1.0889312707031393, -0.91982671690257123, 0.20207304697458414, -0.67166068637787546,
    0.95596765754899005, -1.0221719543644476, -0.58608277562321132, 1.3759101412106094, -1.5248326186656178, 0.45899911905108348,
    -0.17110319538908014, -1.2481821323757247, -1.0099900955630279, -0.47905187201587363, 1.1955536358579206, 0.43903109498081133,
    -1.1362125905949718, 0.73759268907152054, 0.73685208782102429, -0.31121658158161619, -0.50512565147608868, 1.4855715747577158,
    -0.91680201863787969, -0.42936178324220847, 0.27757846980376422, -1.0302523518491196, -0.97284602521844021, -0.32271946633741611,
    1.4854753508519696, -2.4616224083813041, -0.88914640252587218, 0.94827820021513087, 0.96204953880951694, -1.0013793390733354,
    0.49037095992483837, 0.40665278151852907, -1.4918680997566802, 0.49097568865232133, 1.1528566711000829, -1.1450874949141043,
    -0.73571354612706197, 1.8033041578832876, 1.0658509946281489, 0.6440590652237278, -0.18201655960790039, -0.56210366547657353,
    0.66947922114597114, -0.20095918867095897, -0.46263266410069237, 0.50379479487646317, 1.0894922255180877, -2.3299037119857244,
    -2.3133914829425324, -0.51398939739372795, 0.56082536458327681, -0.77639675610557635, 1.6366281822802087, 0.37457638783035824,
    -1.0135687315733433, 0.45730124417758899, 0.24965467348487777, -0.99941155443198881, 0.55100785865357194, 1.9676253728076014,
    -0.30356591626274598, -0.56339679435379408, 0.23925323273700758, 0.43164112176867059, 0.47940350716223401, -0.83739331869500933,
    -0.68886779678210452, 0.73528772397742137, 0.62932334036675852, 0.18986517778800094, -2.5533433874261466, 0.94748175242733801,
    -0.28436427810104603, -1.2052531508974145, 0.2992045342416218, 0.46768201170808354, 2.8356692199229427, -0.75579250715660895,
    1.3928387880795483, -0.72530574742782117, -0.46019756975660986, -0.63000508958258816, -0.51838012314450843, 0.53873878601721181,
    -0.86769750347930297, 0.5029947094689794, -0.86191685447640765, 0.54599775238436443, 0.29145204480484582, -0.45801791258794139,
    -0.22663394734831677, 1.8501734163813763, 1.0808043102881399, -0.42710168960492412, 1.2058349119846434, 0.5832485392187875,
    -0.37369942319271615, -0.3420331066007582, -1.7157982352436505, 0.28553537267262363, -0.43870220288049655, 0.39717757419042354,
    1.1931704515430932, -1.2216124384120894, 1.6817420816552346, -1.8367798312846997, -0.53161807047154663, -0.81732770076521455,
    -1.4213571127517601, 0.72588962156212911, 0.21044983464842948, 0.28888495858995622, -1.3410268631214064, -0.23915691619148302,
    -0.36097406726687387, 0.57366147112642052, 0.31563766927672199, -0.47380570457567583, 0.24559728127911815, -0.82929597030265667,
    -0.81190118320700666, 0.668555554967042, 1.7840866032899407, 0.92474982134203454, 0.21195779592593844, 0.43453161615228764,
    1.3392320688525243, -0.62077147459137905, 0.47378724658485438, -0.46737492503334349, 0.1478382649242376, -1.4726273156156493,
    -1.0822581003859046, -0.55176022396453339, 2.6725509133446437, -0.92523662327103873, 0.46260632046663719, 0.45218097904941162,
    0.72622203201667823, -0.85747105397437406, -0.37326578414534722, 0.51160975991034907, 0.52023390138040504, 0.55398427557047702,
    -0.82367140102817338, -0.62495629973632838, 0.38922299009423733, 0.4239298876353999, -1.1518202625249407, 1.1449179825564146,
    -0.35488469902419278, -0.85724142074833798, 1.3180008339583467, -0.71820653663779122, -1.2697777750330959, -0.85754554719391096,
    -1.6279977868295357, 1.0366078662600355, 0.60542577855579383, 0.53285153579094158, 0.27100084310519301, 1.3856583831297766,
    -0.89323810773123624, -0.59886824824172613, 0.36134604166111672, 0.57197968072885963, 0.83742815416326333, 2.1007314087055566,
    -0.91213705718389004, 0.43017223521151809, -1.0602990312250724, 0.75091853771816752, 0.41938694228871831, 0.35096704179326793,
    -1.1922316165924343, -0.093225492258094636, -0.50844618117340445, 0.86794302207505813, -0.39198998070928304, -0.55073936418194769,
    -1.3031725455885876, -1.1677486748102366, 0.7865688628842088, 2.4656675246932078, -0.26401508849682293, 1.3639413591635605,
    0.42627266278302095, 0.52207581889368793, 1.3092120044576858, -2.6447495397054057, -1.4229053301448362, 1.6598767650500146,
    -2.3925421007343473, 2.3956646493547376, -0.22790341444452225, 1.2441641561172403, -1.7072615843489753, -0.46262236901996678,
    -1.2409844105669297, 0.43849805006760401, -0.23743671924552232, 0.86064038697169609, 0.59346012435631534, 0.49673265924330068,
    -1.0008170640777911, -0.162226074660412, -0.65144784582922488, -0.3269568199362104, 0.48074234108808134, -0.48118449840001931,
    0.40996812674531097, -0.26226700095486993, 0.8075119021663496, -0.65326275544552359, 2.0282163301294127, -0.4990503707567312,
    -0.79859595831756758, -0.48806025206428277, -1.2932250979687705, 1.9678706575115232, 0.55471867760442295, 0.95767203875103823,
    1.3743564461351732, -0.76553400988646547, -1.3329597836685918, -1.0579770436818752, -0.69569574875160933, -0.38489693518449503,
    -0.34143043730476186, -1.875008036684797, 0.60963341627035306, 1.5500691116299068, -0.59417494457402054, -0.83460881125961206,
    -0.19149751730566852, 0.65708532057220681, -0.97507719167310369, 0.72893502932851795, -0.72609254619413677, 0.22244621578963911,
    0.71203981580583475, -1.7150318262081041, -0.51395192860719019, -1.863991851305111, 0.87086810385066926, 0.24871072280963519,
    0.60853165412494881, -2.3018486605191524, 0.49978327653867716, 0.86182898402053731, 0.15034592727897109, 1.7559230761623628,
    0.69202875087708537, 2.0217889608939519, 0.70798497150905337, 0.13099797701289381, -0.24516736709729359, 0.48980589059006036,
    0.44681579244472353, 0.40285713940526002, -1.0402855398543842, 0.46232720108797476, 0.17982346089125656, -0.38293500631862365,
    -0.46778107202674063, -0.57274373391551447, -0.46939444851004641, 0.75605463268830553, 1.9500030212696393, 0.35259719982134891,
    0.52052423399627845, 2.0882086027332138, -0.45551602055958973, 0.66788985383591193, 0.59314539523034238, -1.3526031362673272,
    1.0075032435735234, 1.0871026353810431, -0.52620093658607703, -1.0249751160655491, -0.28455316752816306, 0.1274628489132929,
    2.0199485942533504, -0.32838082533724783, -1.1701449735234826, 1.9527289020232532, -0.4727382931804352, -1.9421334833163857,
    0.51322698280246515, -0.50479256257319804, -1.3062360177945787, -1.8112763597347503, -0.95676262405319301, 1.9045906225648011,
    0.34196280968859666, -1.1477453362066858, -1.0355682995468711, 0.41273987334391554, 0.32354838458325008, -0.38576742963365057,
    -0.45288995098579332, 0.84070330673191052, -0.35393784987555349, -1.192039451159802, -1.2906673062130063, -0.56843078797928315,
    -1.0492201959920584, -0.47818174490389748, 2.0080887100759344, 1.4029540150529503, 0.30169768923951673, 0.17903294239204881,
    -0.89014958328287175, 1.0672027015337608, 0.8599618686109447, 3.2707934584437504, 3.1525663056621243, -1.2878061859969354
)
}

#' Return the experimental settings and retained historical tuning coefficients.
#' @return Data frame in manuscript order; no simulation or optimization runs.
#' @details The retained coefficients were selected in the author's earlier
#' tuning experiments and saved in the historical records. Embedding them
#' avoids repeating those searches and preserves the replication inputs.
#' Sample sizes, quantiles and seed blocks specify the experiment, not tuning
#' search outputs. Support thresholds follow the recorded/archived choices.
#' For IQTE, only part of tuning is fixed: c2 multiplies the loading-aligned
#' bound, c2 * ||x_new||_2^2 * sqrt(log(p)/n_k). Each repetition still selects
#' lambda_c and gamma_c by BIC over 40 candidates. The actual parameters are
#' lambda_k = lambda_c * sqrt(log(p)/n_k) and gamma_k = gamma_c * sqrt(log(p)).
#' For IQTE-SC, sc_lambda_c similarly multiplies sqrt(log(p)/n_k).
#' RS gamma1 and gamma2 are retained numerators; each group's bound is gamma_k/n_k.
#' Deb gamma1 and gamma2 multiply sqrt(log(p)/n_k) and sqrt(log(p)), respectively;
#' they index the two constraints, not the two groups. These methods retain
#' those coefficients rather than rerunning their earlier tuning searches.
table1_registry <- function() {
  data.frame(
    setting = c("n300-tau02", "n300-tau05", "n300-tau08", "n500-tau02", "n500-tau05", "n500-tau08", "n900-tau02", "n900-tau05", "n900-tau08"),
    n1 = c(300L, 300L, 300L, 500L, 500L, 500L, 900L, 900L, 900L),
    n2 = c(300L, 300L, 300L, 550L, 550L, 550L, 800L, 800L, 800L),
    tau = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8, 0.2, 0.5, 0.8),
    iqte_c2 = c(0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 6.0, 4.5, 6.0),
    sc_lambda_c = c(2, 2, 2, 2, 2, 2, 2, 2, 2),
    sc_support_threshold = c(0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001),
    rs_gamma1 = c(398, 390, 390, 540, 540, 540, 830, 770, 830),
    rs_gamma2 = c(398, 390, 390, 540, 540, 540, 830, 770, 830),
    rs_support_threshold = c(0.100, 0.100, 0.100, 0.010, 0.010, 0.010, 0.001, 0.001, 0.001),
    deb_gamma1 = c(5.5, 5.5, 5.5, 7.8, 7.8, 7.5, 10.8, 10.8, 10.5),
    deb_gamma2 = c(5.5, 5.5, 5.5, 5.2, 5.2, 5.0, 10.8, 10.8, 10.5),
    data_seed_base = c(8200000L, 8300000L, 8400000L, 8500000L, 8600000L, 8700000L, 8100000L, 8900000L, 9000000L),
    method_seed_base = c(9200000L, 9300000L, 9400000L, 9500000L, 9600000L, 9700000L, 9100000L, 9900000L, 10000000L),
    stringsAsFactors = FALSE)
}

#' Return supports selected by the saved replication pilot fits.
#' @return List with IQTE/Deb, IQTE-SC and RS coordinate-index lists.
#' @details For each setting, set.seed(2025) precedes the loading construction
#' and one group-1 pilot sample, separate from the Monte Carlo samples.
#' A penalized quantile fit at tau+h uses LassoLambdaHat with R=1000, alpha=.1;
#' its coefficients give support = which(abs(pilot_coefficients) > threshold).
#' IQTE/Deb use threshold .35; IQTE-SC uses .001; RS uses .1, .01 and .001
#' for n1=300, 500 and 900 respectively. These are selected coordinate indices,
#' not the true coefficient support supplied to an estimator.
#' The lists preserve the saved pilot outputs used by the replication runs,
#' avoiding a new pilot fit at startup. The original drivers also selected
#' support outside the Monte Carlo loop; archived scripts varied in threshold.
#' Within each setting, the saved support is shared across groups/repetitions.
#' Regression coefficients and density estimates are refitted on each sample;
#' variable selection on a new pilot or on each repetition is not performed.
table1_supports <- function() {
  list(
    iqte = list(
      `n300-tau02` = 1:11,
      `n300-tau05` = 1:11,
      `n300-tau08` = c(1L, 2L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 56L, 565L),
      `n500-tau02` = 1:11,
      `n500-tau05` = 1:11,
      `n500-tau08` = 1:11,
      `n900-tau02` = 1:11,
      `n900-tau05` = 1:11,
      `n900-tau08` = 1:11
    ),
    sc = list(
      `n300-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 36L, 47L, 60L, 140L, 162L, 163L, 177L, 184L, 197L, 198L, 207L, 261L, 268L, 303L, 327L, 337L, 366L, 420L, 423L, 442L, 445L, 449L, 455L, 478L, 483L, 515L, 519L, 571L, 574L, 580L, 583L, 594L, 597L),
      `n300-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 20L, 46L, 47L, 64L, 67L, 77L, 82L, 99L, 114L, 134L, 169L, 184L, 197L, 217L, 231L, 241L, 254L, 268L, 271L, 276L, 303L, 306L, 313L, 387L, 471L, 511L, 515L, 537L, 583L, 594L),
      `n300-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 20L, 35L, 47L, 56L, 67L, 82L, 84L, 85L, 88L, 99L, 114L, 168L, 169L, 182L, 189L, 190L, 255L, 267L, 285L, 305L, 315L, 331L, 338L, 366L, 377L, 385L, 389L, 424L, 438L, 447L, 467L, 484L, 530L, 565L, 583L),
      `n500-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 31L, 61L, 94L, 112L, 135L, 141L, 199L, 201L, 211L, 224L, 225L, 236L, 237L, 242L, 300L, 316L, 317L, 347L, 357L, 358L, 377L, 420L, 423L, 432L, 435L, 441L, 503L, 519L, 535L, 539L, 553L, 587L),
      `n500-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 53L, 56L, 113L, 166L, 181L, 182L, 196L, 197L, 201L, 207L, 274L, 316L, 323L, 346L, 362L, 372L, 377L, 423L, 426L, 481L, 507L, 524L, 558L),
      `n500-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 33L, 50L, 79L, 90L, 113L, 128L, 166L, 177L, 187L, 193L, 194L, 197L, 204L, 205L, 211L, 229L, 233L, 237L, 245L, 273L, 274L, 290L, 314L, 409L, 431L, 454L, 456L, 469L, 496L, 501L, 507L, 509L, 522L, 532L, 534L, 543L, 572L, 590L, 593L, 594L),
      `n900-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 36L, 102L, 111L, 129L, 130L, 191L, 206L, 212L, 228L, 229L, 235L, 241L, 293L, 294L, 342L, 343L, 358L, 399L, 430L, 441L, 459L, 472L, 477L, 481L, 501L, 512L, 558L, 599L),
      `n900-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 19L, 108L, 155L, 165L, 171L, 178L, 191L, 225L, 229L, 250L, 297L, 306L, 334L, 339L, 379L, 398L, 433L, 434L, 437L, 447L, 461L, 462L, 477L, 514L, 571L, 596L),
      `n900-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 14L, 108L, 123L, 141L, 168L, 191L, 252L, 289L, 304L, 310L, 337L, 338L, 340L, 357L, 377L, 413L, 434L, 455L, 477L, 486L, 561L, 571L, 592L, 593L, 596L)
    ),
    rs = list(
      `n300-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 47L, 140L, 163L, 198L, 207L, 303L, 337L, 366L, 423L, 445L, 455L, 483L, 515L, 571L, 594L, 597L),
      `n300-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 20L, 47L, 64L, 82L, 99L, 184L, 197L, 231L, 268L, 313L, 515L, 583L),
      `n300-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 20L, 56L, 67L, 85L, 169L, 267L, 285L, 331L, 338L, 366L, 377L, 530L, 565L),
      `n500-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L, 31L, 61L, 94L, 112L, 135L, 199L, 211L, 224L, 225L, 237L, 242L, 300L, 316L, 317L, 347L, 357L, 358L, 377L, 420L, 423L, 432L, 435L, 441L, 503L, 519L, 535L, 539L, 553L, 587L),
      `n500-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 53L, 56L, 113L, 166L, 181L, 182L, 196L, 197L, 207L, 274L, 323L, 362L, 372L, 377L, 426L, 481L, 507L, 524L, 558L),
      `n500-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 33L, 79L, 90L, 113L, 128L, 166L, 177L, 187L, 193L, 194L, 204L, 205L, 211L, 233L, 237L, 245L, 273L, 274L, 290L, 314L, 431L, 454L, 456L, 469L, 496L, 501L, 507L, 509L, 522L, 532L, 534L, 543L, 590L, 593L, 594L),
      `n900-tau02` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 36L, 102L, 111L, 129L, 130L, 191L, 206L, 212L, 228L, 229L, 235L, 241L, 293L, 294L, 342L, 343L, 358L, 399L, 430L, 441L, 459L, 472L, 477L, 481L, 501L, 512L, 558L, 599L),
      `n900-tau05` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 19L, 108L, 155L, 165L, 171L, 178L, 191L, 225L, 229L, 250L, 297L, 306L, 334L, 339L, 379L, 398L, 433L, 434L, 437L, 447L, 461L, 462L, 477L, 514L, 571L, 596L),
      `n900-tau08` = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 14L, 108L, 123L, 141L, 168L, 191L, 252L, 289L, 304L, 310L, 337L, 338L, 340L, 357L, 377L, 413L, 434L, 455L, 477L, 486L, 561L, 571L, 592L, 593L, 596L)
    )
  )
}

#' Assemble the saved inputs and historical rules for all four methods.
#' This lookup performs no pilot fitting or tuning search; numerical engines
#' above refit the models and perform the remaining IQTE BIC selection.
#' @param n Sample sizes: c(300,300), c(500,550), or c(900,800).
#' @param p Number of covariates, fixed at 600 for the historical settings.
#' @param tau Quantile level: .2, .5, or .8.
#' @param B Positive number of Monte Carlo attempts; default 1000.
#' @return Named list iqte, sc, rs, deb; all share the loading and data seed.
#' @details The repetition b uses data_seed_base+b and method_seed_base+b.
#' Seed blocks match the previous simulations; settings use common random
#' numbers within each four-method comparison. Failed fits are not replaced.
table1_configs <- function(n=c(300L,300L), p=600L, tau=.2, B=1000L) {
  if (!is.numeric(n) || length(n)!=2L || anyNA(n) || any(!is.finite(n)) ||
      any(n<1 | n>.Machine$integer.max) || any(n != as.integer(n)) ||
      !is.numeric(p) || length(p)!=1L || is.na(p) || p!=600L ||
      !is.numeric(tau) || length(tau)!=1L || !is.finite(tau) ||
      !is.numeric(B) || length(B)!=1L || !is.finite(B) ||
      B<1 || B>.Machine$integer.max || B!=as.integer(B))
    stop("Invalid Table 1 configuration.")
  registry <- table1_registry()
  match_row <- which(registry$n1==n[1L] & registry$n2==n[2L] & registry$tau==tau)
  if (length(match_row)!=1L) stop("Use a historical Table 1 sample-size pair and tau=.2, .5 or .8.")
  row <- registry[match_row,,drop=FALSE]
  if (B > .Machine$integer.max-max(row$data_seed_base,row$method_seed_base))
    stop("B would exceed the valid range of the historical random seeds.")
  supports <- table1_supports()
  # True functionals were evaluated from the simulation model and saved loading.
  # They are reference values for evaluation, not estimated from simulation results.
  truth_by_tau <- list(
    c(b1=-1.6109602583127862, b2=0.99034216481938098),
    c(b1=1.4925000000000002, b2=1.6800000000000002),
    c(b1=4.5959602583127896, b2=2.3696578351806199)
  )
  true_values <- truth_by_tau[[match(tau,c(.2,.5,.8))]]
  # Keep the saved truth for audit; regenerated truth is checked with a tolerance.
  true_delta <- c(-2.6013024231321671, -0.1875, 2.2263024231321697)[[match(tau,c(.2,.5,.8))]]
  shared <- list(setting=row$setting, n=as.integer(n), p=600L, tau=row$tau,
    B=as.integer(B), rho=.5, idx=2:11, x_new=table1_loading(),
    rng_kind=c("Mersenne-Twister","Inversion","Rejection"),
    data_seed_base=row$data_seed_base, method_seed_base=row$method_seed_base,
    true_values=true_values, true_delta=true_delta,
    loading=list(seed=2025L, construction="historical_three_pass",
      lambda=sqrt(log(600)/900), inflate=.001, max_pass=3L,
      depends_on_tau=FALSE, construction_target_satisfied=FALSE))
  iqte <- sc <- rs <- deb <- shared
  iqte$support <- deb$support <- supports$iqte[[row$setting]]
  sc$support <- supports$sc[[row$setting]]
  rs$support <- supports$rs[[row$setting]]
  iqte$lambda_grid <- seq(.8,1.5,.1)
  iqte$gamma_grid <- seq(2,2.4,.1)
  iqte$c2 <- row$iqte_c2
  sc$lambda_c <- row$sc_lambda_c
  sc$support_threshold <- row$sc_support_threshold
  rs$gamma1_rank <- row$rs_gamma1; rs$gamma2_rank <- row$rs_gamma2
  rs$support_threshold <- row$rs_support_threshold; rs$eps <- 0
  deb$gamma1_factor <- row$deb_gamma1; deb$gamma2_factor <- row$deb_gamma2
  configurations <- list(iqte=iqte,sc=sc,rs=rs,deb=deb)
  for (method in names(configurations)) {
    configuration <- configurations[[method]]
    threshold <- if (method %in% c("iqte","deb")) .35 else configuration$support_threshold
    h <- min(tau*(1-tau)/2,n[1L]^(-1/6))
    configuration$pilot <- list(group=1L,n=as.integer(n[1L]),p=600L,
      target_tau=tau,h=h,tau=tau+h,R=1000L,alpha=.1,
      support_threshold=threshold,support=configuration$support,
      seed=2025L,shared_across_groups_and_repetitions=TRUE,
      source_policy="Independent pilot fixed before Monte Carlo; saved coordinate indices embedded in source.")
    configurations[[method]] <- configuration
  }
  configurations
}
