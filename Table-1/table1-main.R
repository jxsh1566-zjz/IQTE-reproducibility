# Reproduce Table 1. 
# Open this file in RStudio and click Source;
# or run:
#   Rscript --vanilla table1-main.R.
# No working-directory edit is needed and keep table1-functions.R beside this file.
# The only saved output is results1.xlsx. 

# ---------------- User settings ----------------
run_all <- FALSE      # TRUE: all nine Table 1 configurations; FALSE: n/tau below.
n <- c(300L, 300L)    # Default setting.
p <- 600L             # Historical Table 1 dimension.
tau <- 0.2            # Supported quantiles: 0.2, 0.5, 0.8.
B <- 1000L            # The number of Monte Carlo replications
workers <- NULL       # NULL: choose automatically; or set e.g. 2L to request two workers paralelly.
check_only <- FALSE   # TRUE: check e.g. whether packages required has been installed before run the procedure.
output_file <- NULL   # NULL: or set an explicit path to save the final result.
# ------------------------------------------------

# Find this file from source() or Rscript, without changing getwd().
.table1_sources <- vapply(sys.frames(), function(frame) {
  path <- frame$ofile
  if (is.character(path) && length(path)==1L && file.exists(path) &&
      identical(basename(path),'table1-main.R')) path else ''
}, character(1))
.table1_sources <- .table1_sources[nzchar(.table1_sources)]
.table1_sourced <- length(.table1_sources)>0L
if (.table1_sourced) {
  .table1_file <- tail(.table1_sources,1L)
} else {
  .table1_arg <- grep('^--file=',commandArgs(trailingOnly=FALSE),value=TRUE)
  if (length(.table1_arg)==1L) .table1_file <- sub('^--file=','',.table1_arg)
  else if (file.exists('table1-main.R')) .table1_file <- 'table1-main.R'
  else stop('Use the Source button for table1-main.R or run Rscript --vanilla table1-main.R.')
}
.table1_dir <- dirname(normalizePath(.table1_file,winslash='/',mustWork=TRUE))
.table1_functions <- file.path(.table1_dir,'table1-functions.R')
if (!file.exists(.table1_functions)) stop('Keep table1-functions.R in the same folder as table1-main.R.')
source(.table1_functions,local=FALSE)

# Optional command-line overrides; the settings above are sufficient in RStudio.
# Examples: table1-main.R --check-only; table1-main.R --all; table1-main.R --B 2 --workers 2.
.table1_args <- if(.table1_sourced) character() else commandArgs(trailingOnly=TRUE)
while(length(.table1_args)) {
  key <- .table1_args[1L]; .table1_args <- .table1_args[-1L]
  if(key=='--check-only') check_only <- TRUE
  else if(key=='--all') run_all <- TRUE
  else if(key %in% c('--B','--workers','--output')) {
    if(!length(.table1_args)) stop('Missing value after ',key)
    value <- .table1_args[1L]; .table1_args <- .table1_args[-1L]
    if(key=='--B') B <- suppressWarnings(as.numeric(value))
    if(key=='--workers') workers <- if(value=='auto') NULL else suppressWarnings(as.numeric(value))
    if(key=='--output') output_file <- value
  } else stop('Unknown option: ',key,'. Use --check-only, --all, --B, --workers or --output.')
}

# Prevent nested BLAS threading; each worker handles one independent repetition.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
           VECLIB_MAXIMUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
simulation <- table1_run(source_file=.table1_functions,n=n,p=p,tau=tau,B=B,
  run_all=run_all,workers=workers,output_file=output_file,check_only=check_only)
