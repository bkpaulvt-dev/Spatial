# B1 (docs/plans/plan_v9_recluster_starts_depth.md): R mclust EEE with G = K, initialised on all observations (deterministic),
# on the z-scored 20 PCs of every saved seed-0 embedding (written by scripts/v9_b1_recluster.py --prep).
# Smallest inputs first; resumable (an embedding with a label file is skipped).
#   Rscript scripts/v9_b1_mclust.R results/v9_b1/csv results/v9_b1/mclust [default]
# Third argument "default" (whole-brain sections, plan amendment 1): default initialisation on a random subset, set.seed(1).
suppressPackageStartupMessages(library(mclust))
args <- commandArgs(trailingOnly = TRUE); dir <- args[1]; out <- args[2]; use_default <- length(args) > 2 && args[3] == "default"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
files <- list.files(dir, pattern = "__k[0-9]+\\.csv$", full.names = TRUE); files <- files[order(file.size(files))]
status <- file.path(out, "status.csv")
for (f in files) {
  p <- strsplit(sub("\\.csv$", "", basename(f)), "__")[[1]]; ds <- p[1]; sec <- p[2]; m <- p[3]; k <- as.integer(sub("k", "", p[4]))
  lf <- file.path(out, paste0(ds, "__", sec, "__", m, ".txt")); if (file.exists(lf)) next
  Z <- as.matrix(read.csv(f, header = FALSE)); n <- nrow(Z); t0 <- Sys.time()
  fit <- tryCatch(if (use_default) { set.seed(1); Mclust(Z, G = k, modelNames = "EEE", verbose = FALSE) } else
                    Mclust(Z, G = k, modelNames = "EEE", verbose = FALSE, initialization = list(subset = 1:n)), error = function(e) e)
  secs <- as.numeric(Sys.time() - t0, units = "secs")
  ok <- !inherits(fit, "error") && !is.null(fit)
  if (ok) writeLines(as.character(fit$classification), lf)
  row <- data.frame(dataset = ds, section = sec, method = m, n = n, status = if (ok) "ok" else paste("error:", if (inherits(fit, "error")) conditionMessage(fit) else "NULL fit"),
                    seconds = round(secs, 1), loglik_per_obs = if (ok) fit$loglik / n else NA)
  write.table(row, status, sep = ",", row.names = FALSE, col.names = !file.exists(status), append = file.exists(status))
  cat(ds, sec, m, n, round(secs), if (ok) "ok" else "error", "\n"); flush.console()
}
cat("MCLUST_DONE\n")
