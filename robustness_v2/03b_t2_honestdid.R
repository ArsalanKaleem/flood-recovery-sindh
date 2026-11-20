# T2 (c): HonestDiD sensitivity bounds (Rambachan and Roth 2023, Review of Economic Studies 90(5):2555-2591;
# R package HonestDiD, CRAN / https://github.com/asheshrambachan/HonestDiD).
# Inputs from 03_t2_trend_sensitivity.py: event-study coefficients with reference k = -1 and their district-clustered
# covariance (published convention), for the published panel (1 pre-period: k = -2) and the extension (2 pre-periods:
# k = -3, -2), both FE versions, NDVI.
# Relative magnitudes (Delta^RM, Mbar = 0 ... 2): post-period violations bounded by Mbar x the largest pre-period
#   violation. Smoothness (Delta^SD, M = 0 ... 0.02): the slope of the violation may change by at most M per season.
# Targets: k = 0 (shock), k = 8, mean of k = 6..8 (persistent gap). 95 % robust CIs; "breakdown" = smallest Mbar (M)
# at which the CI includes 0. Decision rule 5: "modest" = Mbar <= 1.
# NOTE: with reference k = -1, all coefficients are the published ones minus b_-1; this is HonestDiD's convention.
suppressMessages(library(HonestDiD))
set.seed(20221001)
args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args)) args[1] else "data/honestdid_inputs"
out <- list()
for (tag in c("ndvi_pub_twfe", "ndvi_ext_twfe", "ndvi_pub_dsfe", "ndvi_ext_dsfe")) {
  b <- read.csv(file.path(base, paste0("beta_", tag, ".csv")))
  V <- as.matrix(read.csv(file.path(base, paste0("vcov_", tag, ".csv")), row.names = 1))
  k <- as.integer(sub("b_", "", b$name))
  o <- order(k); k <- k[o]; beta <- b$beta[o]; V <- V[o, o]
  pre <- sum(k < 0); post <- sum(k >= 0)
  targets <- list(k0 = as.numeric(k[k >= 0] == 0), k8 = as.numeric(k[k >= 0] == 8),
                  mean6_8 = as.numeric(k[k >= 0] %in% 6:8) / 3)
  for (tn in names(targets)) {
    l <- targets[[tn]]
    orig <- constructOriginalCS(betahat = beta, sigma = V, numPrePeriods = pre, numPostPeriods = post, l_vec = l)
    rm <- createSensitivityResults_relativeMagnitudes(betahat = beta, sigma = V, numPrePeriods = pre,
            numPostPeriods = post, l_vec = l, Mbarvec = seq(0, 2, by = 0.25),
            grid.lb = -1, grid.ub = 1, gridPoints = 2000)   # explicit grid: the default missed k = 0 (empty set)
    sd <- createSensitivityResults(betahat = beta, sigma = V, numPrePeriods = pre, numPostPeriods = post,
            l_vec = l, Mvec = seq(0, 0.02, by = 0.0025))
    rm$restriction <- "relative_magnitude"; names(rm)[names(rm) == "Mbar"] <- "M"
    sd$restriction <- "smoothness"
    keep <- c("lb", "ub", "M", "restriction")
    d <- rbind(as.data.frame(rm)[, keep], as.data.frame(sd)[, keep],
               data.frame(lb = orig$lb, ub = orig$ub, M = NA, restriction = "original"))
    d$spec <- tag; d$target <- tn; d$n_pre <- pre
    out[[paste(tag, tn)]] <- d
    cat(tag, tn, "done\n")
  }
}
res <- do.call(rbind, out)
write.csv(res, "results/tables/t2_honestdid.csv", row.names = FALSE)
print(res)
cat("HonestDiD version:", as.character(packageVersion("HonestDiD")), "\n")
