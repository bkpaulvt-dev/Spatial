# Manuscript V11, N1 Model A check (docs/plans/plan_variation.md): REML variance components with lme4 on the crossed design,
# Gaussian mixture, all 9 methods and the 4 learned methods. Compared in scripts/variation_analysis.py with the expected-mean-square estimates.
#   Rscript scripts/variation_lme4_check.R      (env R 4.3.3 with lme4 from $BASE/Rlib)
suppressPackageStartupMessages(library(lme4, lib.loc = c("/mnt/disk/bikashkumar/SpatialBench/Rlib", .libPaths())))
d <- read.csv("results/cs_fits.csv", colClasses = c(section = "character"))
d <- d[d$clusterer == "gmm", ]
d$ms <- interaction(d$method, d$section, drop = TRUE); d$mss <- interaction(d$ms, d$seed, drop = TRUE)
dir.create("results/variation", showWarnings = FALSE)
for (sub in c("all", "learned")) {
  x <- if (sub == "all") d else d[d$method %in% c("histar", "graphst", "stagate", "spaceflow"), ]
  f <- lmer(ari ~ 1 + (1 | section) + (1 | method) + (1 | ms) + (1 | mss), data = x, REML = TRUE)
  v <- as.data.frame(VarCorr(f))
  comp <- c(section = "section", method = "method", ms = "method_section", mss = "seed", Residual = "start")[v$grp]
  write.csv(data.frame(component = comp, vcov = v$vcov), sprintf("results/variation/lme4_gmm_%s.csv", sub), row.names = FALSE)
  cat(sub, "\n"); print(v[, c("grp", "vcov")])
}
