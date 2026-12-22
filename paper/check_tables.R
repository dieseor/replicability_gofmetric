# Compare Tables 2-7 of the paper in arXiv with the archived results.
#
#   Rscript paper/check_tables.R

# LaTeX source of the paper
file <- tempfile()
download.file("https://arxiv.org/src/2609.38158v2", file, mode = "wb",
              quiet = TRUE)
dir <- tempfile()
untar(file, exdir = dir)
tex <- readLines(file.path(dir, "gof_metric_spaces_arxiv.tex"))

# Text without comments, spaces and the commands used in the tables
tex <- sub("(^|[^\\\\])%.*", "\\1", tex)
tex <- gsub("\\\\(mathbf|mathrm|textbf|texttt|underline)|[${} ]", "", tex)
tex <- gsub("\\_", "_", paste(tex, collapse = ""), fixed = TRUE)

# Check that the paper has the rows of a table, in the same order
check <- function(table, rows) {
  text <- tex
  for (row in rows) {
    start <- regexpr(row, text, fixed = TRUE)
    if (start < 0) stop(table, " of the paper does not have ", row)
    text <- substring(text, start + nchar(row))
  }
  cat(table, ": equal to the archived results\n", sep = "")
}

# Rows of a table with the numbers of a matrix
rows <- function(x, digits) {
  apply(x, 1, function(x) paste(sprintf("%.*f", digits, x), collapse = "&"))
}
archive <- function(file) read.csv(file.path("paper/artifacts/tables", file))

# Table 2, from its replications. Two of them failed and were run again.
summarize <- function(bootstrap) {
  files <- Sys.glob(sprintf(
    "paper/artifacts/bootstrap_comparison/%s_batches/*.csv", bootstrap
  ))
  runs <- subset(do.call(rbind, lapply(files, read.csv)), status == "ok")
  stopifnot(table(runs$d, runs$scenario) == 1000)
  by_design <- function(column, f) {
    tapply(runs[[column]], runs[c("d", "scenario")], f)
  }
  list(ks = 100 * by_design("ks_reject", mean),
       cvm = 100 * by_design("cvm_reject", mean),
       seconds = by_design("elapsed_seconds", median))
}
slow <- summarize("slow")
fast <- summarize("fast")
check("Table 2", c(rows(slow$ks - fast$ks, 1), rows(slow$cvm - fast$cvm, 1),
                   rows(slow$seconds, 1), rows(fast$seconds, 1),
                   rows(slow$seconds / fast$seconds, 0)))

# Table 3. Each row has the rates for the five sample sizes.
x <- archive("rejection_rates.csv")
x <- x[order(x$scenario, x$d, x$beta, x$n), c("ks", "cvm")]
check("Table 3", rows(matrix(t(x), ncol = 10, byrow = TRUE), 1))

# Table 4
x <- archive("sunspots_gof.csv")
estimates <- c("temporal_weight1", "temporal_alpha1", "temporal_beta1",
               "temporal_alpha2", "temporal_beta2", "a_N", "b_N", "c")
check("Table 4", paste(rows(x[1, estimates], 2), rows(t(x$p_value), 4),
                       sep = "&"))

# Table 5
x <- archive("comets_gof.csv")
half <- paste(rows(x[c("AIC", "BIC")], 1),
              rows(x[c("ks_pvalue", "cvm_pvalue")], 4), sep = "&")
check("Table 5", paste(half[x$period == "long"], half[x$period == "short"],
                       sep = "&"))
# Its text has the estimates of C2 for the long period and of UB for both
x <- x[c(1, 6, 5), c("mu1", "mu2", "mu3", "rho", "weight_uniform", "alpha",
                     "beta")]
check("Text of Table 5", sprintf("%.4f", na.omit(c(t(x)))))

# Table 6
x <- archive("wind_gof.csv")[2:1, ]
check("Table 6", sprintf("%d&(%.2f,%.2f,%.2f)^\\top&%.1f&%.4f&%.4f", x$n_valid,
                         x$mu1_hat, x$mu2_hat, x$mu3_hat, x$kappa_hat,
                         x$p_value_KS, x$p_value_CvM))

# Table 7
x <- archive("compositions_ks_cvm.csv")
bhep <- archive("hz_pvalues.csv")
stopifnot(x$dataset == bhep$dataset)
check("Table 7", sprintf("%s&%d&%d&%.4f&%.4f&%.4f", x$dataset, x$n,
                         x$ilr_dimension, x$ks_pvalue, x$cvm_pvalue,
                         bhep$p_value))
