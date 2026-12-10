# V10 (docs/plans/plan_v10_unscaled_recluster.md): R mclust EEE with G = K on the CSVs written by scripts/v10_recluster.py.
# Same model and initialisation as scripts/v9_b1_mclust.R; two workers can share one folder: each embedding is claimed with a lock
# directory, and a worker keeps looking for new CSVs until the folder holds a READY file and nothing is left to claim.
#   Rscript scripts/v10_mclust.R <csv folder> <output folder> <full|default> <worker name>
# full: initialisation on all observations (deterministic); default: default initialisation on a random subset after set.seed(1).
suppressPackageStartupMessages(library(mclust))
args <- commandArgs(trailingOnly = TRUE); dir <- args[1]; out <- args[2]; use_default <- args[3] == "default"; worker <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
status <- file.path(out, paste0("status_", worker, ".csv"))
repeat {
  ready <- file.exists(file.path(dir, "READY"))
  files <- list.files(dir, pattern = "__k[0-9]+\\.csv$", full.names = TRUE)
  files <- files[order(-file.size(files))]                       # largest first, so the two workers finish together
  claimed <- FALSE
  for (f in files) {
    p <- strsplit(sub("\\.csv$", "", basename(f)), "__")[[1]]; ds <- p[1]; sec <- p[2]; m <- p[3]; k <- as.integer(sub("k", "", p[4]))
    key <- paste0(ds, "__", sec, "__", m)
    if (!dir.create(file.path(out, paste0(key, ".lock")), showWarnings = FALSE)) next   # taken by this or the other worker
    claimed <- TRUE
    lf <- file.path(out, paste0(key, ".txt"))
    Z <- as.matrix(read.csv(f, header = FALSE)); n <- nrow(Z); t0 <- Sys.time()
    fit <- tryCatch(if (use_default) { set.seed(1); Mclust(Z, G = k, modelNames = "EEE", verbose = FALSE) } else
                      Mclust(Z, G = k, modelNames = "EEE", verbose = FALSE, initialization = list(subset = 1:n)), error = function(e) e)
    secs <- as.numeric(Sys.time() - t0, units = "secs")
    ok <- !inherits(fit, "error") && !is.null(fit)
    if (ok) writeLines(as.character(fit$classification), lf)
    row <- data.frame(dataset = ds, section = sec, method = m, n = n,
                      status = if (ok) "ok" else "error", error = if (inherits(fit, "error")) gsub("[\r\n,]", " ", conditionMessage(fit)) else if (ok) "" else "NULL fit",
                      seconds = round(secs, 1), loglik_per_obs = if (ok) fit$loglik / n else NA, worker = worker)
    write.table(row, status, sep = ",", row.names = FALSE, col.names = !file.exists(status), append = file.exists(status))
    cat(ds, sec, m, n, round(secs), if (ok) "ok" else "error", "\n"); flush.console()
    break                                                           # re-list: new CSVs may have arrived
  }
  if (!claimed) { if (ready) break else Sys.sleep(60) }
}
cat("MCLUST_DONE", dir, "\n")
