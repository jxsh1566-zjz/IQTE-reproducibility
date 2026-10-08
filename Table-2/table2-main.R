# Reproduce Table 2.
# Open this file in RStudio and click Source;
# or run:
#   Rscript --vanilla table2-main.R
# No working-directory edit is needed. Keep table2-functions.R and Cleaned-data.csv beside this file.
# The only saved output is results2.xlsx.

# ---------------- User settings ----------------
seed <- 20261007L      # Random seed for the initial Lasso penalties.
check_only <- FALSE   # TRUE: only check that the required packages and data are available.
data_file <- NULL     # NULL: use Cleaned-data.csv beside this file; or set an explicit data path.
output_file <- NULL   # NULL: save results2.xlsx beside this file; or set an explicit output path.
# ------------------------------------------------

# Find this file from source() or Rscript, without changing getwd().
.table2_sources <- vapply(sys.frames(),function(frame) {
  path <- frame$ofile
  if(is.character(path) && length(path)==1L && file.exists(path) &&
     identical(basename(path),'table2-main.R')) path else ''
},character(1))
.table2_sources <- .table2_sources[nzchar(.table2_sources)]
.table2_sourced <- length(.table2_sources)>0L
if(.table2_sourced) {
  .table2_file <- tail(.table2_sources,1L)
} else {
  .table2_arg <- grep('^--file=',commandArgs(trailingOnly=FALSE),value=TRUE)
  if(length(.table2_arg)==1L) .table2_file <- sub('^--file=','',.table2_arg)
  else if(file.exists('table2-main.R')) .table2_file <- 'table2-main.R'
  else stop('Use the Source button for table2-main.R or run Rscript --vanilla table2-main.R.')
}
.table2_dir <- dirname(normalizePath(.table2_file,winslash='/',mustWork=TRUE))
.table2_functions <- file.path(.table2_dir,'table2-functions.R')
if(!file.exists(.table2_functions)) stop('Keep table2-functions.R in the same folder as table2-main.R.')
source(.table2_functions,local=FALSE)

# Optional command-line overrides; the settings above are sufficient in RStudio.
# Examples: table2-main.R --check-only; table2-main.R --output results2.xlsx
.table2_args <- if(.table2_sourced) character() else commandArgs(trailingOnly=TRUE)
while(length(.table2_args)) {
  key <- .table2_args[1L]; .table2_args <- .table2_args[-1L]
  if(key=='--check-only') check_only <- TRUE
  else if(key %in% c('--seed','--data','--output')) {
    if(!length(.table2_args)) stop('Missing value after ',key)
    value <- .table2_args[1L]; .table2_args <- .table2_args[-1L]
    if(key=='--seed') seed <- suppressWarnings(as.numeric(value))
    if(key=='--data') data_file <- value
    if(key=='--output') output_file <- value
  } else stop('Unknown option: ',key,'. Use --check-only, --seed, --data or --output.')
}
if(is.null(data_file)) data_file <- file.path(.table2_dir,'Cleaned-data.csv')
if(is.null(output_file)) output_file <- file.path(.table2_dir,'results2.xlsx')
# Limit internal threading in the numerical libraries.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
           VECLIB_MAXIMUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
analysis <- table2_reproduce(data_file=data_file,output_file=output_file,
                              seed=seed,check_only=check_only)
