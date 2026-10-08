# Functions for reproducing Figure 1; companion entry point: figure1-main.R.
# Sections: shared IQTE numerical core, Figure 1 analysis/plotting, then data
# preparation and the tuning values retained from earlier parameter searches.
# Sourcing this file does not run an analysis. Fits use Cleaned-data.csv;
# saved tuning avoids repeating the historical search, not the model fitting.

# ---- Shared IQTE numerical core ----

#' Cache design quantities that are independent of subject, quantile and tuning.
#' @param X A finite numeric design matrix.
#' @return Design, second moments and row rank for equivalent QP formulations.
table2_design <- function(X) {
  stopifnot(is.matrix(X), all(is.finite(X)))
  list(X = X, n = nrow(X), p = ncol(X), B = t(X) / nrow(X),
       Sigma = crossprod(X) / nrow(X), rank = qr(X, tol = 1e-10)$rank)
}

#' Fit the original three Lasso quantile regressions for one subject and group.
#' @param design Cached design; y is the group's observed response.
#' @param tau Target quantile.
#' @details Calls and their RNG order match the archived iqte() function.
#' Default Lasso penalties use random draws in quantreg. They are NOT shared
#' across subjects: preserving these calls avoids changing the archived rule.
#' Signed sparsity estimates, bandwidth and residual <= 0 convention are kept.
#' @return Initial coefficients, residuals, signed sparsity and all three fits.
table2_prepare <- function(design, y, tau) {
  started <- proc.time()[['elapsed']]
  h <- min(design$n^(-1/6), tau * (1 - tau) / 2)
  initial <- quantreg::rq.fit.lasso(design$X, y, tau = tau)
  upper <- quantreg::rq.fit.lasso(design$X, y, tau = tau + h)
  lower <- quantreg::rq.fit.lasso(design$X, y, tau = tau - h)
  sf <- as.numeric(lower$residuals - upper$residuals) / (2 * h)
  beta <- as.numeric(initial$coefficients)
  residual <- as.numeric(y - design$X %*% beta)
  if (any(!is.finite(c(sf, beta, residual))) || mean(sf^2) <= 0)
    stop('Nonfinite regression output or zero weighted objective.')
  list(tau = tau, h = h, beta = beta, residual = residual, sf = sf,
       score = tau - as.numeric(residual <= 0),
       fits = list(initial = initial, upper = upper, lower = lower),
       elapsed_seconds = proc.time()[['elapsed']] - started)
}

#' Solve the original IQTE QP using OSQP with two equivalent representations.
#' @param design,prepared Cached design and original nuisance fits.
#' @param loading Subject's covariates; lambda and gamma are saved actual bounds.
#' @param representation "observation" uses w = X m / ||loading||_2 when X has
#' full row rank; "coefficient" uses v = m / ||loading||_2 as an independent check.
#' @param tolerance OSQP absolute and relative convergence tolerances.
#' @details Both representations retain all three original constraints. Scaling
#' the objective by a positive constant and normalizing the loading do not change
#' the optimizer. No ridge, sparsity floor, tuning change or solver fallback is used.
#' @return Original-unit group estimate/variance, projection and solver diagnostics.
table2_solve <- function(design, prepared, loading, lambda, gamma,
                         representation = c('observation', 'coefficient'), tolerance = 1e-8) {
  started <- proc.time()[['elapsed']]
  representation <- match.arg(representation)
  norm_loading <- sqrt(sum(loading^2))
  stopifnot(length(loading) == design$p, all(is.finite(loading)),
            norm_loading > 0, is.finite(lambda), is.finite(gamma), lambda >= 0, gamma >= 0)
  unit <- loading / norm_loading
  objective_scale <- mean(prepared$sf^2)
  if (representation == 'observation') {
    if (design$rank != design$n) stop('Observation representation requires full row rank.')
    P <- Matrix::Diagonal(design$n, 2 * prepared$sf^2 / objective_scale)
    A <- rbind(design$B, as.numeric(crossprod(unit, design$B)), diag(design$n))
  } else {
    P <- Matrix::forceSymmetric(Matrix::Matrix(
      2 * crossprod(design$X, design$X * prepared$sf^2) / objective_scale, sparse = TRUE))
    A <- rbind(design$Sigma, as.numeric(crossprod(unit, design$Sigma)), design$X)
  }
  A <- Matrix::Matrix(A, sparse = TRUE)
  lo <- c(unit - lambda, 1 - lambda, rep(-gamma, design$n))
  hi <- c(unit + lambda, 1 + lambda, rep(gamma, design$n))
  settings <- osqp::osqpSettings(eps_abs = tolerance, eps_rel = tolerance,
    max_iter = 100000L, verbose = FALSE, polishing = TRUE, delta = 1e-10,
    polish_refine_iter = 10L, warm_starting = FALSE)
  qp <- osqp::osqp(P = P, q = numeric(ncol(P)), A = A, l = lo, u = hi, pars = settings)
  solved <- qp@Solve()
  if (!identical(solved$info$status, 'solved'))
    stop(sprintf('OSQP status: %s (%s).', solved$info$status, representation))
  if (any(!is.finite(c(solved$x, solved$y)))) stop('Nonfinite OSQP solution.')
  w <- if (representation == 'observation') solved$x else as.numeric(design$X %*% solved$x)
  normalized_moment <- as.numeric(design$B %*% w)
  constraint_violation <- max(0, abs(normalized_moment - unit) - lambda,
    abs(sum(unit * normalized_moment) - 1) - lambda, abs(w) - gamma)
  gradient <- as.numeric(P %*% solved$x)
  dual_part <- as.numeric(crossprod(A, solved$y))
  stationarity <- max(abs(gradient + dual_part)) / (1 + max(abs(gradient), abs(dual_part)))
  ax <- as.numeric(A %*% solved$x)
  complementarity <- max(abs(pmax(solved$y, 0) * (hi - ax)),
                         abs(pmin(solved$y, 0) * (lo - ax))) /
    (1 + abs(sum(solved$x * gradient)))
  if (constraint_violation > 2e-6 || stationarity > 2e-6 || complementarity > 2e-6)
    stop(sprintf('QP diagnostics failed: primal=%g stationarity=%g complementarity=%g',
                 constraint_violation, stationarity, complementarity))
  projection <- norm_loading * w
  weighted_projection <- projection * prepared$sf
  estimate <- sum(loading * prepared$beta) + sum(weighted_projection * prepared$score) / design$n
  variance <- prepared$tau * (1 - prepared$tau) * sum(weighted_projection^2) / design$n^2
  stopifnot(is.finite(estimate), is.finite(variance), variance >= 0)
  list(estimate = estimate, variance = variance, projection = projection,
       objective = sum(weighted_projection^2) / design$n,
       status = solved$info$status, iterations = solved$info$iter,
       representation = representation, constraint_violation = constraint_violation,
       stationarity = stationarity, complementarity = complementarity,
       elapsed_seconds = proc.time()[['elapsed']] - started, solver_info = solved$info)
}

#' Run all 15 Table 2 combinations, retaining original nuisance RNG call order.
#' @param data Parsed data; parameters is a numeric 15 by 4 historical tuning matrix.
#' @param seed Recorded seed for the previously unspecified Lasso penalty randomness.
#' @return Results in g/dL, fitted nuisance objects, projections and elapsed times.
table2_run <- function(data, parameters, seed = 20261007L) {
  started <- proc.time()[['elapsed']]
  stopifnot(is.matrix(parameters), all(dim(parameters) == c(15L, 4L)))
  RNGkind('Mersenne-Twister', 'Inversion', 'Rejection')
  set.seed(seed)
  initial_rng <- .Random.seed
  designs <- lapply(data$X, table2_design)
  taus <- c(.2, .5, .8)
  rows <- vector('list', 15L)
  details <- vector('list', 15L)
  warnings <- character()
  for (i in 1:5) for (j in 1:3) {
    index <- 3L * (i - 1L) + j
    row_started <- proc.time()[['elapsed']]
    prepared <- solutions <- vector('list', 2L)
    for (k in 1:2) {
      withCallingHandlers({
        prepared[[k]] <- table2_prepare(designs[[k]], data$y[[k]], taus[j])
        solutions[[k]] <- table2_solve(designs[[k]], prepared[[k]], data$loadings[i, ],
                                     parameters[index, k], parameters[index, k + 2L])
      }, warning = function(w) {
        warnings <<- c(warnings, sprintf('row %d group %d: %s', index, k, conditionMessage(w)))
        invokeRestart('muffleWarning')
      })
    }
    estimate <- (solutions[[1]]$estimate - solutions[[2]]$estimate) * .001
    variance <- (solutions[[1]]$variance + solutions[[2]]$variance) * 1e-6
    rows[[index]] <- data.frame(SEQN = data$SEQN[i], tau = taus[j], estimate = estimate,
      se = sqrt(variance), lower = estimate - 1.96 * sqrt(variance),
      upper = estimate + 1.96 * sqrt(variance), lambda1 = parameters[index, 1],
      lambda2 = parameters[index, 2], gamma1 = parameters[index, 3], gamma2 = parameters[index, 4],
      preparation_seconds = sum(vapply(prepared, function(z) z$elapsed_seconds, numeric(1))),
      optimization_seconds = sum(vapply(solutions, function(z) z$elapsed_seconds, numeric(1))),
      total_seconds = proc.time()[['elapsed']] - row_started,
      max_constraint_violation = max(vapply(solutions, function(z) z$constraint_violation, numeric(1))),
      max_stationarity = max(vapply(solutions, function(z) z$stationarity, numeric(1))),
      max_complementarity = max(vapply(solutions, function(z) z$complementarity, numeric(1))))
    details[[index]] <- list(subject = i, tau = taus[j], prepared = prepared, solutions = solutions)
    cat(sprintf('SEQN=%s tau=%.1f estimate=%.8f CI=[%.8f, %.8f] %.3fs\n',
                data$SEQN[i], taus[j], estimate, rows[[index]]$lower, rows[[index]]$upper,
                rows[[index]]$total_seconds))
    flush.console()
  }
  list(summary = do.call(rbind, rows), details = details, designs = designs,
       seed = seed, initial_rng = initial_rng, final_rng = .Random.seed, warnings = warnings,
       elapsed_seconds = proc.time()[['elapsed']] - started)
}

# ---- Figure 1 analysis and plotting ----

#' Reproduce the Figure 1 estimates from the accompanying analysis data.
#' @param data_file Path to Cleaned-data.csv.
#' @param output_file Destination PNG in an existing directory.
#' @param seed Seed at the beginning of the full archived analysis sequence.
#' @param check_only Check inputs and packages without fitting or saving.
#' @return Invisibly, the estimates, fits, timings and diagnostics in memory.
#' @details The figure originally followed Table 2 in RealData.R. Recreating
#' those 15 fits in memory restores the same random Lasso penalty sequence.
#' Table 2 is not exported. The next eight quantiles use their own historical
#' bounds and retain the original score, variance and 1.96 interval multiplier.
figure1_reproduce <- function(data_file, output_file, seed=20261007L, check_only=FALSE) {
  if(length(seed)!=1L || !is.numeric(seed) || !is.finite(seed) || seed<0 ||
     seed>.Machine$integer.max || seed!=floor(seed)) stop('seed must be a nonnegative integer.')
  if(!is.logical(check_only) || length(check_only)!=1L || is.na(check_only))
    stop('check_only must be TRUE or FALSE.')
  packages <- c('quantreg','Matrix','osqp')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Install the missing R packages: ',paste(missing,collapse=', '))
  if(utils::packageVersion('osqp')<'1.0.0') stop('The native solver requires osqp >= 1.0.0.')
  if(!is.character(data_file) || length(data_file)!=1L || !file.exists(data_file))
    stop('Keep Cleaned-data.csv beside figure1-main.R.')
  if(!is.character(output_file) || length(output_file)!=1L ||
     !dir.exists(dirname(output_file)) || tolower(tools::file_ext(output_file))!='png')
    stop('output_file must be a .png path in an existing directory.')
  if(!capabilities('png')) stop('This R installation does not support PNG output.')
  data <- table2_data(data_file)
  parameters <- figure1_parameters()
  if(any(!is.finite(c(data$X[[1L]],data$X[[2L]],data$y[[1L]],data$y[[2L]],data$loadings))))
    stop('The analysis data contain nonfinite values.')
  runtime <- list(R=as.character(getRversion()),packages=setNames(vapply(packages,
    function(x)as.character(utils::packageVersion(x)),character(1)),packages))
  if(check_only) {
    cat('Data, dependencies and PNG support verified; no fits or output.\n')
    cat('Figure 1: SEQN 30592, tau=0.1,...,0.8; eight historical tuning rows.\n')
    print(runtime)
    return(invisible(list(data=data,parameters=parameters,runtime=runtime)))
  }
  if(file.access(dirname(output_file),2L)!=0L) stop('The PNG output directory is not writable.')
  started <- proc.time()[['elapsed']]
  cat('Recreating the preceding Table 2 analysis in memory to retain the RNG sequence.\n')
  preceding <- table2_run(data,table2_parameters(),seed=as.integer(seed))
  RNGkind('Mersenne-Twister','Inversion','Rejection')
  assign('.Random.seed',preceding$final_rng,envir=.GlobalEnv)
  initial_rng <- .Random.seed
  designs <- preceding$designs
  loading <- data$loadings[4L,]
  taus <- (1:8)/10
  rows <- details <- vector('list',length(taus))
  warnings <- character()
  curve_started <- proc.time()[['elapsed']]
  cat('Computing Figure 1.\n')
  for(j in seq_along(taus)) {
    row_started <- proc.time()[['elapsed']]
    prepared <- solutions <- vector('list',2L)
    for(k in 1:2) withCallingHandlers({
      prepared[[k]] <- table2_prepare(designs[[k]],data$y[[k]],taus[j])
      solutions[[k]] <- table2_solve(designs[[k]],prepared[[k]],loading,
                                    parameters[j,k],parameters[j,k+2L])
    },warning=function(w) {
      warnings <<- c(warnings,sprintf('tau=%s group=%d: %s',taus[j],k,conditionMessage(w)))
      invokeRestart('muffleWarning')
    })
    estimate <- (solutions[[1L]]$estimate-solutions[[2L]]$estimate)*.001
    se <- sqrt(solutions[[1L]]$variance+solutions[[2L]]$variance)*.001
    rows[[j]] <- data.frame(SEQN=30592L,tau=taus[j],estimate=estimate,se=se,
      lower=estimate-1.96*se,upper=estimate+1.96*se,
      group1_estimate=solutions[[1L]]$estimate*.001,
      group2_estimate=solutions[[2L]]$estimate*.001,
      lambda1=parameters[j,1L],lambda2=parameters[j,2L],
      gamma1=parameters[j,3L],gamma2=parameters[j,4L],
      max_constraint_violation=max(vapply(solutions,function(s)s$constraint_violation,numeric(1))),
      elapsed_seconds=proc.time()[['elapsed']]-row_started)
    details[[j]] <- list(prepared=prepared,solutions=solutions)
    cat(sprintf('tau=%.1f estimate=%.8f CI=[%.8f, %.8f]\n',taus[j],estimate,
                rows[[j]]$lower,rows[[j]]$upper))
  }
  analysis <- list(summary=do.call(rbind,rows),details=details,parameters=parameters,
    seed=as.integer(seed),initial_rng=initial_rng,final_rng=.Random.seed,
    preceding_seconds=preceding$elapsed_seconds,
    curve_seconds=proc.time()[['elapsed']]-curve_started,
    computation_seconds=proc.time()[['elapsed']]-started,
    warnings=c(preceding$warnings,warnings),runtime=runtime,
    input_md5=unname(tools::md5sum(data_file)),output_file=output_file)
  statuses <- unlist(lapply(details,function(d)vapply(d$solutions,function(s)s$status,character(1))))
  stopifnot(length(statuses)==16L,all(statuses=='solved'))
  analysis$solver_status <- statuses
  exported <- tryCatch({figure1_export(analysis,output_file);TRUE},error=function(e)e)
  if(inherits(exported,'error')) {
    analysis$status <- 'export_failed'
    warning('Computation completed, but PNG export failed: ',conditionMessage(exported),
            '\nThe result remains in memory. Retry with figure1_export(analysis).',call.=FALSE)
    return(invisible(analysis))
  }
  analysis$status <- 'complete'
  cat(sprintf('Figure computation: %.3fs; preceding analysis: %.3fs; total computation: %.3fs.\n',
              analysis$curve_seconds,analysis$preceding_seconds,analysis$computation_seconds))
  cat(sprintf('Figure QPs solved: 16/16; warnings across both stages: %d\n',length(analysis$warnings)))
  invisible(analysis)
}

#' Draw Figure 1 from the eight computed estimates and pointwise intervals.
#' @param summary Data frame returned in figure1_reproduce()$summary.
#' @return NULL invisibly; draws to the active graphics device.
#' @details The shaded region joins pointwise 95% interval endpoints. It is
#' not a simultaneous confidence band. Dashed lines are +/- 0.01 g/dL reference
#' levels. No smoothing or monotone rearrangement is applied.
figure1_draw <- function(summary) {
  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  par(mar=c(4.2,5.4,.6,.8),mgp=c(2.7,.7,0),las=1,
      family='sans',lend='round',bg='white')
  # Retain the manuscript limits unless an interval extends beyond them.
  ylim <- range(c(-.11,.11,summary$lower,summary$upper))
  plot(summary$tau,summary$estimate,type='n',axes=FALSE,xlab='',ylab='',
       xlim=c(.065,.835),ylim=ylim,xaxs='i',yaxs='i')
  abline(v=seq(.1,.8,.1),h=seq(-.1,.1,.025),col='#ECECEC',lwd=.7)
  abline(v=seq(.2,.8,.2),h=seq(-.1,.1,.05),col='#E2E2E2',lwd=.7)
  polygon(c(summary$tau,rev(summary$tau)),c(summary$lower,rev(summary$upper)),
          col=adjustcolor('blue',alpha.f=.20),border=NA)
  abline(h=c(-.01,.01),col='#929292',lty=2,lwd=1)
  lines(summary$tau,summary$estimate,col='blue',lwd=2.5)
  points(summary$tau,summary$estimate,pch=16,col='black',cex=.65)
  axis(1,at=seq(.2,.8,.2),labels=sprintf('%.1f',seq(.2,.8,.2)),
       tck=-.012,col='#444444',col.axis='#444444')
  axis(2,at=seq(-.1,.1,.05),labels=sprintf('%.2f',seq(-.1,.1,.05)),
       tck=-.012,col='#444444',col.axis='#444444')
  box(col='#444444',lwd=.7)
  mtext('Quantile Level',side=1,line=2.5,cex=1.1)
  mtext(expression(paste('Treatment Effect of ',plain(CHBrCl)[2],
        ' on HDL cholesterol (g/dL)')),side=2,line=3.6,las=0,cex=1)
  invisible(NULL)
}

#' Save the computed Figure 1 as the sole persistent output.
#' @param analysis The in-memory result returned by figure1_reproduce().
#' @param output_file PNG path, defaulting to the original requested path.
#' @return Invisibly, the saved PNG path; does not fit any models.
#' @details Uses base R graphics, 10 by 6 inches, 300 dpi. No plotting package,
#' external image or template is required.
figure1_export <- function(analysis,output_file=analysis$output_file) {
  summary <- analysis$summary
  stopifnot(is.data.frame(summary),nrow(summary)==8L,
            identical(summary$tau,(1:8)/10),all(summary$SEQN==30592L),
            all(is.finite(as.matrix(summary[c('estimate','se','lower','upper')]))),
            all(summary$lower<=summary$estimate),all(summary$upper>=summary$estimate))
  if(!dir.exists(dirname(output_file)) || tolower(tools::file_ext(output_file))!='png')
    stop('Use a .png path in an existing directory.')
  settings <- list(filename=output_file,width=3000,height=1800,res=300,pointsize=12,bg='white')
  if(capabilities('cairo')) settings$type <- 'cairo'
  do.call(grDevices::png,settings)
  device <- grDevices::dev.cur()
  on.exit(if(device %in% grDevices::dev.list()) grDevices::dev.off(device),add=TRUE)
  figure1_draw(summary)
  grDevices::dev.off(device)
  cat('Figure:',normalizePath(output_file,winslash='/'),'\n')
  invisible(output_file)
}

# ---- Analysis inputs and saved tuning ----

#' Read and standardize the archived NHANES data exactly as RealData.R.
#' @param path Path to the archived Cleaned-data.csv.
#' @return The two designs/responses, five loadings, respondent IDs and raw data.
#' @details The five subjects are those used in the archived analysis. Their
#' loadings are calculated from the supplied covariates with the same training
#' sample standardization as the design; they are not tuned or entered as
#' arbitrary vectors. Cleaned-data.csv remains the required analysis input.
table2_data <- function(path) {
  raw <- read.csv(path)
  stopifnot(nrow(raw) == 130L, ncol(raw) == 105L)
  prediction <- raw[126:130, ]
  sample <- raw[1:125, ]
  high <- which(sample$LBXVBM > mean(sample$LBXVBM))
  loading <- prediction[, -c(1, 2, 3, 6)]
  design <- sample[, -c(1, 2, 3, 6)]
  for (j in seq_len(ncol(design))) {
    if (!(j %in% c(10L, 73L))) {
      loading[, j] <- (loading[, j] - mean(design[, j])) / sqrt(var(design[, j]))
      design[, j] <- scale(design[, j])
    }
  }
  X <- list(as.matrix(design[high, ]), as.matrix(design[-high, ]))
  y <- list(as.numeric(sample[high, 2]), as.numeric(sample[-high, 2]))
  stopifnot(identical(vapply(X, nrow, integer(1)), c(49L, 76L)),
            ncol(X[[1]]) == 101L,
            identical(as.integer(prediction$SEQN), c(30258L, 30519L, 30536L, 30592L, 30645L)))
  list(X = X, y = y, loadings = as.matrix(loading), SEQN = prediction$SEQN,
       raw = raw, exposure_cutoff = mean(sample$LBXVBM))
}

#' Return the saved tuning parameters for Table 2.
#' @return A 15 by 4 numeric matrix, with columns lambda1, lambda2, gamma1,
#'   gamma2 (the archived column labels V1, ..., V4 are retained).
#' @details These values were selected in the author's earlier tuning work
#' and saved in code-revision/Tuning_parameter1.csv, which RealData.R reads.
#' This version uses those recorded tuning values without rerunning the earlier
#' parameter search; it does not reconstruct the original search trajectory.
#' Embedding the recorded precision saves search time and preserves the inputs
#' for reproducibility; the estimates and confidence intervals are recomputed.
#' No external tuning CSV is needed. Each consecutive block of three rows
#' corresponds to SEQN 30258, 30519, 30536, 30592, 30645, in that order;
#' within each block, tau is 0.2, 0.5, 0.8. These are actual projection bounds,
#' not fixed penalties for the Lasso fits in table2_prepare().
table2_parameters <- function() {
  matrix(c(
    0.153448796832006, 0.123212489178692, 2.36311147121288, 1.71862652451846,
    0.398966871763214, 0.271067476193123, 3.65208136460173, 2.57793978677769,
    0.460346390496017, 0.271067476193123, 2.36311147121288, 2.57793978677769,
    0.460346390496017, 0.172497484850169, 1.93345484008327, 1.71862652451846,
    0.460346390496017, 0.271067476193123, 2.79276810234250, 2.57793978677769,
    0.460346390496017, 0.123212489178692, 3.65208136460173, 1.71862652451846,
    0.460346390496017, 0.271067476193123, 3.43725304903692, 2.57793978677769,
    0.429656631129615, 0.147854987014431, 3.43725304903692, 1.71862652451846,
    0.460346390496017, 0.246424978357385, 2.57793978677769, 2.36311147121288,
    0.460346390496017, 0.271067476193123, 3.00759641790731, 1.71862652451846,
    0.460346390496017, 0.271067476193123, 2.79276810234250, 1.93345484008327,
    0.460346390496017, 0.271067476193123, 1.71862652451846, 1.71862652451846,
    0.460346390496017, 0.147854987014431, 3.22242473347212, 1.93345484008327,
    0.460346390496017, 0.271067476193123, 3.65208136460173, 2.57793978677769,
    0.460346390496017, 0.172497484850169, 3.65208136460173, 2.14828315564808
  ), nrow = 15L, ncol = 4L, byrow = TRUE,
  dimnames = list(NULL, c("V1", "V2", "V3", "V4")))
}

#' Return the historical bounds for the eight Figure 1 quantiles.
#' @return Numeric matrix with columns lambda1, lambda2, gamma1 and gamma2.
#' @details These bounds were selected during earlier tuning and saved in
#' Tuning_parameter2.csv. We retain its recorded values to save search time
#' and reproduce the analysis inputs; the quantile fits and intervals are
#' recomputed from Cleaned-data.csv. No external tuning CSV is read.
#' Rows follow tau = 0.1, ..., 0.8 for SEQN 30592, using the first eight rows
#' of the archived file. Its ninth row was not used in the original figure.
#' Bounds are used without further scaling. The Table 2 parameters above are
#' also retained to reproduce the preceding fits and their RNG call sequence.
figure1_parameters <- function() {
  matrix(c(
    .398966872, .147854987, 2.363111471, 2.148283156,
    .460346390, .221782481, 3.007596418, 1.718626525,
    .460346390, .172497485, 1.933454840, 1.718626525,
    .460346390, .271067476, 2.792768102, 2.363111471,
    .460346390, .271067476, 2.792768102, 1.933454840,
    .460346390, .271067476, 2.792768102, 2.577939787,
    .460346390, .246424978, 2.792768102, 1.933454840,
    .460346390, .271067476, 1.718626525, 1.718626525
  ), nrow=8L, ncol=4L, byrow=TRUE,
  dimnames=list(NULL,c('V1','V2','V3','V4')))
}
