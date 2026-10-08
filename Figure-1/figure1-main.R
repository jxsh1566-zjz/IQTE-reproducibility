# Reproduce Figure 1.
# Open this file in RStudio and click Source;
# or run:
#   Rscript --vanilla figure1-main.R
# No working-directory edit is needed. Keep figure1-functions.R and Cleaned-data.csv beside this file.
# The only saved output is Figure1.png.

# ---------------- User settings ----------------
seed <- 20261007L      # Random seed for the initial Lasso penalties.
check_only <- FALSE   # TRUE: only check that the required packages and data are available.
data_file <- NULL     # NULL: use Cleaned-data.csv beside this file; or set an explicit data path.
output_file <- NULL   # NULL: save Figure1.png beside this file; or set an explicit output path.
# ------------------------------------------------

# Find this file from source() or Rscript, without changing getwd().
.figure1_sources <- vapply(sys.frames(),function(frame) {
  path <- frame$ofile
  if(is.character(path) && length(path)==1L && file.exists(path) &&
     identical(basename(path),'figure1-main.R')) path else ''
},character(1))
.figure1_sources <- .figure1_sources[nzchar(.figure1_sources)]
.figure1_sourced <- length(.figure1_sources)>0L
if(.figure1_sourced) {
  .figure1_file <- tail(.figure1_sources,1L)
} else {
  .figure1_arg <- grep('^--file=',commandArgs(trailingOnly=FALSE),value=TRUE)
  if(length(.figure1_arg)==1L) .figure1_file <- sub('^--file=','',.figure1_arg)
  else if(file.exists('figure1-main.R')) .figure1_file <- 'figure1-main.R'
  else stop('Use the Source button for figure1-main.R or run Rscript --vanilla figure1-main.R.')
}
.figure1_dir <- dirname(normalizePath(.figure1_file,winslash='/',mustWork=TRUE))
.figure1_functions <- file.path(.figure1_dir,'figure1-functions.R')
if(!file.exists(.figure1_functions)) stop('Keep figure1-functions.R in the same folder as figure1-main.R.')
source(.figure1_functions,local=FALSE)

# Optional command-line overrides; the settings above are sufficient in RStudio.
# Examples: figure1-main.R --check-only; figure1-main.R --output Figure1.png
.figure1_args <- if(.figure1_sourced) character() else commandArgs(trailingOnly=TRUE)
while(length(.figure1_args)) {
  key <- .figure1_args[1L]; .figure1_args <- .figure1_args[-1L]
  if(key=='--check-only') check_only <- TRUE
  else if(key %in% c('--seed','--data','--output')) {
    if(!length(.figure1_args)) stop('Missing value after ',key)
    value <- .figure1_args[1L]; .figure1_args <- .figure1_args[-1L]
    if(key=='--seed') seed <- suppressWarnings(as.numeric(value))
    if(key=='--data') data_file <- value
    if(key=='--output') output_file <- value
  } else stop('Unknown option: ',key,'. Use --check-only, --seed, --data or --output.')
}
if(is.null(data_file)) data_file <- file.path(.figure1_dir,'Cleaned-data.csv')
if(is.null(output_file)) output_file <- file.path(.figure1_dir,'Figure1.png')
# Limit internal threading in the numerical libraries.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
           VECLIB_MAXIMUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
analysis <- figure1_reproduce(data_file=data_file,output_file=output_file,
                              seed=seed,check_only=check_only)
