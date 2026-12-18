# Do R mclust 6.0.1 (the version of the ten-seed experiment) and 6.1.3 (the version of the marker-gene refits) give the same labels?
# Refits the seed-0 embeddings of GraphST and STAGATE on DLPFC 151673 with seeds 1 to 10 in the version found in <library> and counts the
# spots whose label differs from the archived refit (results/markers/labels). Output: results/markers/mclust_version_check.csv
#   Rscript --vanilla scripts/marker_version_check.R <library with mclust 6.0.1>
a <- commandArgs(trailingOnly = TRUE); suppressPackageStartupMessages(library(mclust, lib.loc = a[1]))
v <- as.character(packageVersion("mclust", lib.loc = a[1])); out <- NULL
for (m in c("graphst", "stagate")) {
  Z <- as.matrix(read.csv(sprintf("results/markers/csv/dlpfc__151673__%s__k7.csv", m), header = FALSE))
  L <- read.csv(sprintf("results/markers/labels/dlpfc__151673__%s.csv", m))
  for (r in 1:10) {
    set.seed(r); f <- Mclust(Z, G = 7, modelNames = "EEE", verbose = FALSE)
    out <- rbind(out, data.frame(method = m, seed = r, mclust = v, archived_mclust = "6.1.3", spots = nrow(Z), labels_differ = sum(f$classification != L[[r]])))
  }
}
write.csv(out, "results/markers/mclust_version_check.csv", row.names = FALSE); print(out)
