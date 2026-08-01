# Compare selection by cross-validated TSS against selection by AIC/AICc on the
# candidate grids in data/. Regenerates the tables and the figure of
# docs/04_empirical_evidence.md.
#
#   Rscript analysis/compare_tss_aic.R
#
# Each input is one species: 72 rows, one per temperature x precipitation pair,
# fitted with maxentcpp on a fixed presence set with fixed feature classes and a
# fixed regularization multiplier, and cross-validated on 4 spatial blocks.

root <- if (dir.exists("data")) "." else ".."
if (!dir.exists(file.path(root, "data"))) {
  stop("run this from the repository root: Rscript analysis/compare_tss_aic.R")
}

datasets <- c(
  "fusco2024_carolinensis" = "Sciurus carolinensis",
  "pinus_flexilis"         = "Pinus flexilis",
  "pinus_strobiformis"     = "Pinus strobiformis",
  "pinus_pungens"          = "Pinus pungens",
  "pinus_rigida"           = "Pinus rigida"
)

read_grid <- function(dataset) {
  path <- file.path(root, "data",
                    paste0(dataset, "_maxent_model_selection.csv"))
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  d[d$success, ]
}

summarise <- function(dataset, label) {
  d <- read_grid(dataset)
  tss_win <- d[which.max(d$tss_cv), ]
  aic_win <- d[which.min(d$AIC), ]
  aicc_win <- d[which.min(d$AICc), ]
  data.frame(
    species      = label,
    n_models     = nrow(d),
    n_used       = paste(unique(d$n_used), collapse = "/"),
    k_min        = min(d$k_nonzero),
    k_max        = max(d$k_nonzero),
    tss_winner   = paste0(tss_win$temp, " x ", tss_win$precip),
    tss_best     = tss_win$tss_cv,
    tss_aic_rank = rank(d$AIC, ties.method = "min")[which.max(d$tss_cv)],
    aic_winner   = paste0(aic_win$temp, " x ", aic_win$precip),
    aic_tss      = aic_win$tss_cv,
    delta_aicc   = tss_win$AICc - aicc_win$AICc,
    spearman     = stats::cor(d$tss_cv, -d$AIC, method = "spearman"),
    stringsAsFactors = FALSE
  )
}

res <- do.call(rbind, Map(summarise, names(datasets), unname(datasets)))
rownames(res) <- NULL

cat("\n")
print(res, digits = 3)
cat("\n")

# The point of the exercise: how much cross-validated discrimination is given up
# by the model a delta AICc < 2 filter would leave standing.
cat("TSS given up by selecting on AICc: ",
    paste(sprintf("%.2f", res$tss_best - res$aic_tss), collapse = ", "), "\n")
cat("delta AICc of the TSS winner:      ",
    paste(sprintf("%.0f", res$delta_aicc), collapse = ", "), "\n\n")

utils::write.csv(res, file.path(root, "data", "tss_vs_aic_summary.csv"),
                 row.names = FALSE)

# One panel per species: every candidate, AIC against cross-validated TSS.
fig <- file.path(root, "figures", "tss_vs_aic.png")
dir.create(dirname(fig), showWarnings = FALSE, recursive = TRUE)
grDevices::png(fig, width = 1500, height = 350, res = 120)
graphics::par(mfrow = c(1, 5), mar = c(4, 4, 3, 1))
for (i in seq_along(datasets)) {
  d <- read_grid(names(datasets)[i])
  graphics::plot(d$AIC, d$tss_cv, pch = 16, col = "grey40", cex = 0.7,
                 xlab = "AIC", ylab = if (i == 1) "cross-validated TSS" else "",
                 main = unname(datasets)[i], font.main = 3)
  t_win <- d[which.max(d$tss_cv), ]
  a_win <- d[which.min(d$AIC), ]
  graphics::points(t_win$AIC, t_win$tss_cv, pch = 1, cex = 2.2, lwd = 2,
                   col = "#1b7837")
  graphics::points(a_win$AIC, a_win$tss_cv, pch = 1, cex = 2.2, lwd = 2,
                   col = "#762a83")
  if (i == 1) {
    graphics::legend("bottomright", bty = "n", cex = 0.8,
                     pch = 1, pt.cex = 1.4, pt.lwd = 2,
                     col = c("#1b7837", "#762a83"),
                     legend = c("TSS winner", "AIC winner"))
  }
}
grDevices::dev.off()
cat("wrote", fig, "\n")
