# Functions for reproducing Table 2; companion entry point: table2-main.R.
# Sections: IQTE numerical core, analysis/reporting, Excel export, then data
# preparation and the tuning values retained from earlier parameter searches.
# Sourcing this file does not run an analysis. Fits use Cleaned-data.csv;
# saved tuning avoids repeating the historical search, not the model fitting.

# ---- IQTE numerical core ----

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

# ---- Analysis and reporting ----

#' Run the complete Table 2 analysis and export its only persistent result.
#' @param data_file Path to the supplied cleaned analysis CSV, not an RDS file.
#' @param output_file Destination Excel workbook in an existing directory.
#' @param seed Seed for the original stochastic Lasso initialization.
#' @param check_only TRUE validates setup without fitting or saving a file.
#' @return Invisibly the fitted analysis, summary and diagnostics, held in memory.
#' @details The 15 subject/quantile pairs and historical tuning are fixed.
#' Preparation and OSQP calls retain the original order. No parameter search,
#' parallel random streams or precomputed result values are substituted.
table2_reproduce <- function(data_file,output_file,seed=20261007L,check_only=FALSE) {
  if(length(seed)!=1L || !is.numeric(seed) || !is.finite(seed) || seed<0 ||
     seed>.Machine$integer.max || seed!=floor(seed)) stop('seed must be a nonnegative integer.')
  if(!is.logical(check_only) || length(check_only)!=1L || is.na(check_only))
    stop('check_only must be TRUE or FALSE.')
  packages <- c('quantreg','Matrix','osqp')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Install the missing R packages: ',paste(missing,collapse=', '),
    '. For example: install.packages(c("quantreg", "Matrix", "osqp"))')
  if(utils::packageVersion('osqp')<'1.0.0') stop('The native solver requires osqp >= 1.0.0.')
  if(!is.character(data_file) || length(data_file)!=1L || !file.exists(data_file))
    stop('The supplied Cleaned-data.csv was not found. Keep it beside table2-main.R.')
  if(!is.character(output_file) || length(output_file)!=1L || !dir.exists(dirname(output_file)))
    stop('The Excel output directory must already exist.')
  data <- table2_data(data_file)
  parameters <- table2_parameters()
  if(any(!is.finite(c(data$X[[1L]],data$X[[2L]],data$y[[1L]],data$y[[2L]],data$loadings))))
    stop('The analysis data contain nonfinite values.')
  runtime <- list(R=as.character(getRversion()),packages=setNames(vapply(packages,
    function(x)as.character(utils::packageVersion(x)),character(1)),packages))
  data_md5 <- unname(as.character(tools::md5sum(data_file)))
  if(check_only) {
    cat('Data and dependencies verified: 130 observations; groups 49 and 76; 101 covariates.\n')
    cat('Five subjects, tau=0.2/0.5/0.8, historical tuning; no fits or output.\n')
    print(runtime)
    return(invisible(list(data=data,parameters=parameters,runtime=runtime,data_md5=data_md5)))
  }
  if(file.access(dirname(output_file),2L)!=0L) stop('The Excel output directory is not writable.')
  started <- format(Sys.time(),tz='UTC',usetz=TRUE)
  fit <- table2_run(data,parameters,as.integer(seed))
  fit$output_file <- output_file
  fit$runtime <- runtime
  fit$input_md5 <- data_md5
  fit$parameters <- parameters
  statuses <- unlist(lapply(fit$details,function(z)vapply(z$solutions,function(s)s$status,character(1))))
  stopifnot(nrow(fit$summary)==15L,length(statuses)==30L,all(statuses=='solved'))
  fit$diagnostics <- list(
    data='Cleaned-data.csv: cleaned analysis data, 130 observations and 105 columns',
    data_md5=data_md5,
    training='Rows 1:125; exposure groups 49 and 76; 101 covariates after the original column selection',
    prediction='Rows 126:130; SEQN 30258, 30519, 30536, 30592, 30645',
    quantiles='0.2, 0.5, 0.8 for each subject',
    tuning='Historical 15 x 4 bounds embedded in table2-functions.R; no retuning or further rescaling',
    seed=as.integer(seed),
    initialization='90 rq.fit.lasso calls in the archived order; default stochastic penalty preserved',
    units='IQTE and interval limits in g/dL; estimate +/- 1.96 * estimated SE',
    solver='Native OSQP; equivalent observation representation; all three original constraints retained',
    optimization_status=paste(sum(statuses=='solved'),'of',length(statuses),'QP problems solved'),
    max_constraint_violation=max(fit$summary$max_constraint_violation),
    max_stationarity=max(fit$summary$max_stationarity),
    max_complementarity=max(fit$summary$max_complementarity),
    elapsed_seconds=fit$elapsed_seconds,
    warning_count=length(fit$warnings),
    warnings=if(length(fit$warnings))paste(fit$warnings,collapse=' | ') else 'None',
    runtime=paste(runtime$R,paste(names(runtime$packages),runtime$packages,collapse='; ')),
    started_utc=started,completed_utc=format(Sys.time(),tz='UTC',usetz=TRUE),
    precision='Four decimal places in Table2 are display formatting; numeric values retain full precision',
    reproducibility='The archived analysis did not record a seed for random Lasso penalties. Small differences from the printed table can remain, particularly at tau=0.5.'
  )
  fit$session <- capture.output(sessionInfo())
  exported <- tryCatch({table2_write_excel(fit$summary,fit$diagnostics,output_file);TRUE},error=function(e)e)
  if(inherits(exported,'error')) {
    fit$status <- 'export_failed'; fit$export_error <- conditionMessage(exported)
    warning('Computation completed, but Excel export failed: ',fit$export_error,
      '\nThe returned analysis remains in memory. Close Excel and call table2_export(analysis).',call.=FALSE)
    return(invisible(fit))
  }
  fit$status <- 'complete'
  cat(sprintf('Analysis elapsed: %.3f seconds; solved QPs: 30/30; warnings: %d\n',
    fit$elapsed_seconds,length(fit$warnings)))
  cat('Results:',normalizePath(output_file,winslash='/'),'\n')
  invisible(fit)
}

#' Export a completed in-memory analysis without refitting any models.
#' @param analysis Return value from table2_reproduce(), normally named analysis.
#' @param output_file Defaults to the original workbook path.
#' @return Invisibly the saved file path; no RDS/CSV/log files are produced.
table2_export <- function(analysis,output_file=analysis$output_file) {
  stopifnot(is.list(analysis),is.data.frame(analysis$summary),nrow(analysis$summary)==15L,
    is.list(analysis$diagnostics))
  table2_write_excel(analysis$summary,analysis$diagnostics,output_file)
  message('Results: ',normalizePath(output_file,winslash='/'))
  invisible(output_file)
}

# ---- Excel layout and export ----

# Readable OOXML layout authored with Artifact Tool. No external template is read.
table2_excel_parts <- function() {
  list(
    "xl/workbook.xml" = r"---(<?xml version="1.0" ?>
<x:workbook xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheets>
    <x:sheet xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" name="Table2" sheetId="1" r:id="R21116cd214bc4445"/>
    <x:sheet xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" name="Diagnostics" sheetId="2" r:id="Rf55bfd917a444a6c"/>
  </x:sheets>
</x:workbook>)---",
    "xl/styles.xml" = r"---(<?xml version="1.0" ?>
<x:styleSheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:numFmts count="3">
    <x:numFmt numFmtId="200" formatCode="0"/>
    <x:numFmt numFmtId="201" formatCode="0.0"/>
    <x:numFmt numFmtId="202" formatCode="0.0000"/>
  </x:numFmts>
  <x:fonts count="5">
    <x:font>
      <x:sz val="11"/>
      <x:name val="Carlito"/>
    </x:font>
    <x:font>
      <x:sz val="12"/>
      <x:color rgb="FF000000"/>
      <x:name val="Times New Roman"/>
    </x:font>
    <x:font>
      <x:b/>
      <x:sz val="12"/>
      <x:color rgb="FF000000"/>
      <x:name val="Times New Roman"/>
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
  <x:borders count="3">
    <x:border/>
    <x:border>
      <x:top style="thin">
        <x:color rgb="FF000000"/>
      </x:top>
      <x:bottom style="thin">
        <x:color rgb="FF000000"/>
      </x:bottom>
    </x:border>
    <x:border>
      <x:bottom style="thin">
        <x:color rgb="FF000000"/>
      </x:bottom>
    </x:border>
  </x:borders>
  <x:cellStyleXfs count="1">
    <x:xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </x:cellStyleXfs>
  <x:cellXfs count="19">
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
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="2" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="200" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="201" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="202" fontId="1" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="200" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="201" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="202" fontId="1" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="center" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1"/>
    <x:xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="4" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
    <x:xf numFmtId="0" fontId="4" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <x:alignment horizontal="left" vertical="center" wrapText="0"/>
    </x:xf>
  </x:cellXfs>
  <x:cellStyles count="1">
    <x:cellStyle name="Normal" xfId="0"/>
  </x:cellStyles>
</x:styleSheet>)---",
    "xl/theme/theme1.xml" = r"---(<?xml version="1.0" ?>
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
    "xl/sharedStrings.xml" = r"---(<?xml version="1.0" ?>
<x:sst xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main"/>)---",
    "xl/worksheets/sheet1.xml" = r"---(<?xml version="1.0" ?>
<x:worksheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheetViews>
    <x:sheetView showGridLines="0" workbookViewId="0"/>
  </x:sheetViews>
  <x:sheetFormatPr defaultRowHeight="15"/>
  <x:cols>
    <x:col min="1" max="1" width="11" hidden="0" customWidth="1"/>
    <x:col min="2" max="2" width="7" hidden="0" customWidth="1"/>
    <x:col min="3" max="3" width="12" hidden="0" customWidth="1"/>
    <x:col min="4" max="4" width="19" hidden="0" customWidth="1"/>
    <x:col min="5" max="5" width="19" hidden="0" customWidth="1"/>
  </x:cols>
  <x:sheetData>
    <x:row r="1" ht="25" customHeight="1">
      <x:c r="A1" s="6" t="str">
        <x:v>SEQN</x:v>
      </x:c>
      <x:c r="B1" s="6" t="str">
        <x:v>τ</x:v>
      </x:c>
      <x:c r="C1" s="6" t="str">
        <x:v>IQTE</x:v>
      </x:c>
      <x:c r="D1" s="6" t="str">
        <x:v>Lower bound</x:v>
      </x:c>
      <x:c r="E1" s="6" t="str">
        <x:v>Upper bound</x:v>
      </x:c>
    </x:row>
    <x:row r="2" ht="21" customHeight="1">
      <x:c r="A2" s="7" t="n">
        <x:v>30258</x:v>
      </x:c>
      <x:c r="B2" s="8" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C2" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D2" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E2" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="3" ht="21" customHeight="1">
      <x:c r="A3" s="7"/>
      <x:c r="B3" s="8" t="n">
        <x:v>0.5</x:v>
      </x:c>
      <x:c r="C3" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D3" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E3" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="4" ht="21" customHeight="1">
      <x:c r="A4" s="10"/>
      <x:c r="B4" s="11" t="n">
        <x:v>0.8</x:v>
      </x:c>
      <x:c r="C4" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D4" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E4" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="5" ht="21" customHeight="1">
      <x:c r="A5" s="7" t="n">
        <x:v>30519</x:v>
      </x:c>
      <x:c r="B5" s="8" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C5" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D5" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E5" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="6" ht="21" customHeight="1">
      <x:c r="A6" s="7"/>
      <x:c r="B6" s="8" t="n">
        <x:v>0.5</x:v>
      </x:c>
      <x:c r="C6" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D6" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E6" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="7" ht="21" customHeight="1">
      <x:c r="A7" s="10"/>
      <x:c r="B7" s="11" t="n">
        <x:v>0.8</x:v>
      </x:c>
      <x:c r="C7" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D7" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E7" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="8" ht="21" customHeight="1">
      <x:c r="A8" s="7" t="n">
        <x:v>30536</x:v>
      </x:c>
      <x:c r="B8" s="8" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C8" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D8" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E8" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="9" ht="21" customHeight="1">
      <x:c r="A9" s="7"/>
      <x:c r="B9" s="8" t="n">
        <x:v>0.5</x:v>
      </x:c>
      <x:c r="C9" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D9" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E9" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="10" ht="21" customHeight="1">
      <x:c r="A10" s="10"/>
      <x:c r="B10" s="11" t="n">
        <x:v>0.8</x:v>
      </x:c>
      <x:c r="C10" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D10" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E10" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="11" ht="21" customHeight="1">
      <x:c r="A11" s="7" t="n">
        <x:v>30592</x:v>
      </x:c>
      <x:c r="B11" s="8" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C11" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D11" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E11" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="12" ht="21" customHeight="1">
      <x:c r="A12" s="7"/>
      <x:c r="B12" s="8" t="n">
        <x:v>0.5</x:v>
      </x:c>
      <x:c r="C12" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D12" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E12" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="13" ht="21" customHeight="1">
      <x:c r="A13" s="10"/>
      <x:c r="B13" s="11" t="n">
        <x:v>0.8</x:v>
      </x:c>
      <x:c r="C13" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D13" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E13" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="14" ht="21" customHeight="1">
      <x:c r="A14" s="7" t="n">
        <x:v>30645</x:v>
      </x:c>
      <x:c r="B14" s="8" t="n">
        <x:v>0.2</x:v>
      </x:c>
      <x:c r="C14" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D14" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E14" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="15" ht="21" customHeight="1">
      <x:c r="A15" s="7"/>
      <x:c r="B15" s="8" t="n">
        <x:v>0.5</x:v>
      </x:c>
      <x:c r="C15" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D15" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E15" s="9" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
    <x:row r="16" ht="21" customHeight="1">
      <x:c r="A16" s="10"/>
      <x:c r="B16" s="11" t="n">
        <x:v>0.8</x:v>
      </x:c>
      <x:c r="C16" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="D16" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="E16" s="12" t="str">
        <x:v>Pending</x:v>
      </x:c>
    </x:row>
  </x:sheetData>
  <x:pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/>
</x:worksheet>)---",
    "xl/worksheets/sheet2.xml" = r"---(<?xml version="1.0" ?>
<x:worksheet xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <x:sheetViews>
    <x:sheetView showGridLines="0" workbookViewId="0"/>
  </x:sheetViews>
  <x:sheetFormatPr defaultRowHeight="15"/>
  <x:cols>
    <x:col min="1" max="1" width="22" hidden="0" customWidth="1"/>
    <x:col min="2" max="2" width="22" hidden="0" customWidth="1"/>
    <x:col min="3" max="3" width="22" hidden="0" customWidth="1"/>
    <x:col min="4" max="4" width="22" hidden="0" customWidth="1"/>
    <x:col min="5" max="5" width="22" hidden="0" customWidth="1"/>
  </x:cols>
  <x:sheetData>
    <x:row r="1" ht="25" customHeight="1">
      <x:c r="A1" s="18" t="str">
        <x:v>Run diagnostics</x:v>
      </x:c>
      <x:c r="B1" s="18"/>
      <x:c r="C1" s="18"/>
      <x:c r="D1" s="18"/>
      <x:c r="E1" s="18"/>
    </x:row>
    <x:row r="2" ht="25" customHeight="1">
      <x:c r="A2" s="16" t="str">
        <x:v>Main results display four decimal places; numeric values retain full precision.</x:v>
      </x:c>
      <x:c r="B2" s="16"/>
      <x:c r="C2" s="16"/>
      <x:c r="D2" s="16"/>
      <x:c r="E2" s="16"/>
    </x:row>
    <x:row r="3" ht="25" customHeight="1">
      <x:c r="A3" s="16" t="str">
        <x:v>Pending</x:v>
      </x:c>
      <x:c r="B3" s="16"/>
      <x:c r="C3" s="16"/>
      <x:c r="D3" s="16"/>
      <x:c r="E3" s="16"/>
    </x:row>
  </x:sheetData>
  <x:mergeCells>
    <x:mergeCell ref="A1:E1"/>
    <x:mergeCell ref="A2:E2"/>
    <x:mergeCell ref="A3:E3"/>
  </x:mergeCells>
  <x:pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/>
</x:worksheet>)---",
    "_rels/.rels" = r"---(<?xml version="1.0" ?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="/xl/workbook.xml" Id="R3292eeb1dba54b0a"/>
</Relationships>)---",
    "xl/_rels/workbook.xml.rels" = r"---(<?xml version="1.0" ?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="/xl/styles.xml" Id="R06ef6e45bc994897"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="/xl/theme/theme1.xml" Id="Rd8031f575c844615"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/sharedStrings" Target="/xl/sharedStrings.xml" Id="R9aa8434b84544ba6"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="/xl/worksheets/sheet1.xml" Id="R21116cd214bc4445"/>
  <Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="/xl/worksheets/sheet2.xml" Id="Rf55bfd917a444a6c"/>
</Relationships>)---",
    "[Content_Types].xml" = r"---(<?xml version="1.0" ?>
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

table2_zip <- function(archive, files, workdir) {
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

#' Export the fifteen Table 2 estimates to a formatted Excel workbook.
#'
#' The Table2 sheet follows the manuscript layout. Values retain full precision;
#' the displayed estimates and confidence limits use four decimal places.
#' @param summary Data frame with SEQN, tau, estimate, se, lower and upper.
#' @param diagnostics Named list/vector or two-column data frame of run metadata.
#' @param file Destination .xlsx path. This is the only persistent output.
#' @return Invisibly, the normalized destination path.
table2_write_excel <- function(summary, diagnostics = list(), file) {
  check <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
  needed <- c("SEQN", "tau", "estimate", "se", "lower", "upper")
  check(is.data.frame(summary) && all(needed %in% names(summary)), "Table 2 summary is missing required columns.")
  check(all(vapply(summary[needed], is.numeric, logical(1))) &&
          all(is.finite(as.matrix(summary[needed]))), "Table 2 estimates must be finite numeric values.")
  ids <- c(30258L, 30519L, 30536L, 30592L, 30645L)
  keys <- paste(rep(ids, each = 3L), rep(c(0.2, 0.5, 0.8), 5L))
  actual <- paste(summary$SEQN, summary$tau)
  check(nrow(summary) == 15L && !anyDuplicated(actual) && setequal(actual, keys),
        "Table 2 requires the five historical SEQN values at tau = 0.2, 0.5, 0.8.")
  summary <- summary[match(keys, actual), , drop = FALSE]
  check(all(summary$se > 0 & summary$lower <= summary$estimate & summary$estimate <= summary$upper),
        "Invalid standard errors or confidence limits in Table 2.")
  if (!dir.exists(dirname(file))) dir.create(dirname(file), recursive = TRUE)
  check(dir.exists(dirname(file)), "Cannot create Excel output directory.")
  file <- file.path(normalizePath(dirname(file), winslash = "/", mustWork = TRUE), basename(file))
  work <- tempfile("table2-excel-")
  check(dir.create(work), "Cannot create temporary Excel directory.")
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  parts <- table2_excel_parts()
  normalize_xml <- function(xml) {
    xml <- gsub('xmlns:x=', 'xmlns=', xml, fixed = TRUE)
    xml <- gsub('(<\\/?)(x:)', '\\1', xml, perl = TRUE)
    gsub('>\\s+<', '><', xml, perl = TRUE)
  }
  escape <- function(value) {
    value <- enc2utf8(as.character(value))
    value <- gsub("[\x01-\x08\x0B\x0C\x0E-\x1F]", "", value, perl = TRUE)
    for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"), c('"', "&quot;")))
      value <- gsub(pair[1L], pair[2L], value, fixed = TRUE)
    value
  }
  cell <- function(ref, value, style) {
    prefix <- paste0('<c r="', ref, '" s="', style, '"')
    if (length(value) == 0L || is.na(value)) return(paste0(prefix, '/>'))
    if (is.numeric(value)) return(paste0(prefix, '><v>', format(value, digits = 17L, scientific = TRUE,
      trim = TRUE, decimal.mark = "."), '</v></c>'))
    paste0(prefix, ' t="inlineStr"><is><t xml:space="preserve">', escape(substr(value, 1L, 32767L)), '</t></is></c>')
  }
  row <- function(index, values, styles, height = 21L) paste0('<row r="', index, '" ht="', height,
    '" customHeight="1">', paste(vapply(seq_along(values), function(j)
      cell(paste0(LETTERS[j], index), values[[j]], styles[j]), character(1)), collapse = ""), '</row>')
  replace_block <- function(xml, tag, body) {
    loc <- regexpr(paste0('<', tag, '\\b[^>]*>.*?</', tag, '>'), xml, perl = TRUE)
    check(loc[1L] > 0L, paste("Embedded Excel element missing:", tag))
    regmatches(xml, loc) <- paste0('<', tag, '>', body, '</', tag, '>')
    xml
  }
  sheet <- normalize_xml(parts[["xl/worksheets/sheet1.xml"]])
  rows <- row(1L, as.list(c("SEQN", "\u03c4", "IQTE", "Lower bound", "Upper bound")), rep(6L, 5L), 25L)
  for (i in seq_len(nrow(summary))) {
    s <- summary[i, ]
    values <- list(if ((i - 1L) %% 3L == 0L) s$SEQN else NA_real_, s$tau, s$estimate, s$lower, s$upper)
    styles <- if (i %% 3L == 0L) c(10L, 11L, 12L, 12L, 12L) else c(7L, 8L, 9L, 9L, 9L)
    rows <- c(rows, row(i + 1L, values, styles))
  }
  parts[["xl/worksheets/sheet1.xml"]] <- replace_block(sheet, "sheetData", paste(rows, collapse = ""))
  if (is.data.frame(diagnostics)) {
    check(ncol(diagnostics) == 2L, "Excel diagnostics require two columns.")
    names <- as.character(diagnostics[[1L]]); values <- as.list(diagnostics[[2L]])
  } else {
    check(is.list(diagnostics) || is.atomic(diagnostics), "Excel diagnostics must be a named list or vector.")
    names <- names(diagnostics); values <- as.list(diagnostics)
    check(length(names) == length(values), "Excel diagnostics require names.")
  }
  labels <- c("Run diagnostics", "Main results display four decimal places; numeric values retain full precision.")
  if (length(values)) labels <- c(labels, vapply(seq_along(values), function(i)
    paste0(names[i], ": ", paste(as.character(values[[i]]), collapse = ", ")), character(1)))
  labels <- c(labels, "", "Standard errors and tuning parameters")
  extra_columns <- setdiff(names(summary), c("SEQN", "tau", "estimate", "lower", "upper"))
  for (i in seq_len(nrow(summary))) {
    details <- vapply(extra_columns, function(name) paste0(name, "=", paste(as.character(summary[[name]][i]), collapse = ", ")), character(1))
    labels <- c(labels, paste0("SEQN=", summary$SEQN[i], ", tau=", summary$tau[i], ": ", paste(details, collapse = "; ")))
  }
  # A single merged line per diagnostic is wrapped when necessary, without
  # changing the five-column presentation table on the first sheet.
  styles <- normalize_xml(parts[["xl/styles.xml"]])
  styles <- sub('<cellXfs count="19">', '<cellXfs count="20">', styles, fixed = TRUE)
  styles <- sub('</cellXfs>', paste0('<xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1"><alignment horizontal="left" vertical="center" wrapText="1"/></xf></cellXfs>'), styles, fixed = TRUE)
  parts[["xl/styles.xml"]] <- styles
  diagnostic_rows <- vapply(seq_along(labels), function(i) {
    height <- if (i == 1L) 25L else max(25L, 17L * ceiling(nchar(labels[i], type = "width") / 110L))
    row(i, list(labels[i]), if (i == 1L) 18L else 19L, height)
  }, character(1))
  sheet <- normalize_xml(parts[["xl/worksheets/sheet2.xml"]])
  sheet <- replace_block(sheet, "sheetData", paste(diagnostic_rows, collapse = ""))
  sheet <- replace_block(sheet, "mergeCells", paste0('<mergeCell ref="A', seq_along(labels), ':E', seq_along(labels), '"/>', collapse = ""))
  parts[["xl/worksheets/sheet2.xml"]] <- sheet
  for (name in names(parts)) {
    destination <- file.path(work, name)
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    writeLines(enc2utf8(parts[[name]]), destination, useBytes = TRUE)
  }
  temporary <- tempfile("table2-result-", fileext = ".xlsx")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  result <- table2_zip(temporary, names(parts), work)
  check(identical(result, 0L) && file.exists(temporary), "Excel ZIP creation failed.")
  check(setequal(utils::unzip(temporary, list = TRUE)$Name, names(parts)), "Excel ZIP member check failed.")
  check(file.copy(temporary, file, overwrite = TRUE), "Cannot write Excel output. Close it in Excel and retry.")
  invisible(file)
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
