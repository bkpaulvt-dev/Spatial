# Manuscript V11, N4 (docs/plans/plan_variation.md): refit R mclust with set.seed(r), r = 1..10, as scripts/mclust_seed.R
# (Mclust(Z, G = K, modelNames = "EEE"), default initialisation), and keep the labels.
# Input : <csv dir>/<dataset>__<section>__<method>__k<K>.csv (written by scripts/marker_analysis.py prep, full precision)
# Output: <out dir>/<dataset>__<section>__<method>.csv with columns r1..r10 (classification) and <...>__loglik.csv
#   Rscript scripts/marker_mclust_refit.R <csv dir> <out dir> <filename regex>
suppressPackageStartupMessages(library(mclust))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
files <- list.files(dir, pattern = "__k[0-9]+\\.csv$", full.names = TRUE)
if (length(args) > 2) files <- files[grepl(args[3], files)]
for (f in files) {
  parts <- strsplit(sub("\\.csv$", "", basename(f)), "__")[[1]]
  k <- as.integer(sub("k", "", parts[4])); stem <- paste(parts[1:3], collapse = "__")
  dest <- file.path(out, paste0(stem, ".csv"))
  if (file.exists(dest)) next
  Z <- as.matrix(read.csv(f, header = FALSE)); n <- nrow(Z)
  lab <- matrix(NA_integer_, n, 10); ll <- rep(NA_real_, 10); secs <- rep(NA_real_, 10)
  for (r in 1:10) {
    set.seed(r); t0 <- Sys.time()
    m <- tryCatch(Mclust(Z, G = k, modelNames = "EEE", verbose = FALSE), error = function(e) NULL)
    secs[r] <- as.numeric(Sys.time() - t0, units = "secs")
    if (!is.null(m)) { lab[, r] <- m$classification; ll[r] <- m$loglik / n }
  }
  colnames(lab) <- paste0("r", 1:10)
  write.csv(data.frame(rep = 1:10, loglik_per_obs = ll, seconds = secs), file.path(out, paste0(stem, "__loglik.csv")), row.names = FALSE)
  write.csv(lab, paste0(dest, ".part"), row.names = FALSE); file.rename(paste0(dest, ".part"), dest)
  cat(stem, "done", format(Sys.time()), "\n")
}
