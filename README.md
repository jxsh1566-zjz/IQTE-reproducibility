# Reproducibility materials

Codes for **Minimax Rate-Optimal Inference for Individualized Quantile Treatment Effects in High-Dimensional Models**.

## Requirements

R with the `quantreg`, `Matrix` and `osqp` packages (`osqp >= 1.0.0`). 
We use R 4.6.1, quantreg 6.1, Matrix 1.7.6 and osqp 1.0.0. 
If needed, install the packages in R:

```r
install.packages(c("quantreg", "Matrix", "osqp"))
```

## Files and execution

| Folder | Purpose | Run the file | Output |
|---|---|---|---|
| `Table-1` | Display Table 1 of Section 4 | table1-main.R| `results1.xlsx` |
| `Table-2` | Display Table 2 of Section 5 | table2-main.R| `results2.xlsx` |
| `Figure-1` | Display Figure 1 of Section 5 | figure1-main.R | `Figure1.png` |

Each folder has a corresponding `*-functions.R` file containing functions. 
The three parts can be run independently; each main script loads its functions file automatically, so there is no need to run the functions file manually beforehand.
`Table-2` and `Figure-1` also contain the same `Cleaned-data.csv`: the cleaned NHANES analysis data (125 training observations and five prediction subjects).
Keep the files in their supplied folders. 

In RStudio, open the desired `*-main.R` file and click **Source**, where no working directory or file path needs to be changed. 

Alternatively, use Rscript, for example:

```bash
Rscript --vanilla /path/to/Table-1/table1-main.R
```

Results are saved in the corresponding folder. 


If you prefer **Ctrl+Enter**, first set the working directory in the R Console to the folder containing the selected script, for example:

```r
setwd("/path/to/Table-1")
```

Replace this example path with the actual location of `Table-1`, `Table-2` or `Figure-1` on your computer. 
Then execute the corresponding main script from the beginning, selecting complete code blocks.


## Remark

Because reproducing all configurations in Table 1 requires substantial computation time, the default run reproduces only the first row: `n = c(300,300)`, `p = 600`, `tau = 0.2`, with 1,000 Monte Carlo repetitions. 

Edit the settings at the top of `table1-main.R`:

- `run_all <- TRUE`: reproduce all nine configurations.
- `workers <- NULL`: choose parallel workers automatically from CPU availability, or you can set a positive integer, such as `workers <- 2L`, to choose manually.

Table 2 and Figure 1 run their complete analyses by default and take only a few seconds on the tested computer.
