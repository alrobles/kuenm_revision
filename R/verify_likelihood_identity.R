#!/usr/bin/env Rscript
# Verifies the claim docs/01_maxent_likelihood.md rests on: that `fit$loss` is
# the mean negative log-likelihood of the presences under the distribution
# `maxent_project_raw()` puts on the cells, so that loglik = -m * loss.
#
# The algebra of the information criteria is checked first on a synthetic fit;
# the identity itself needs maxentcpp (https://github.com/alrobles/maxentcpp)
# and terra, and is skipped if they are not installed.
#
#   Rscript R/verify_likelihood_identity.R

root <- if (dir.exists("R")) "." else ".."
source(file.path(root, "R", "maxent_information_criteria.R"))

ok <- function(cond, msg) {
  if (!isTRUE(cond)) stop("FAIL: ", msg, call. = FALSE)
  cat("ok  ", msg, "\n")
}

# ---- algebra -----------------------------------------------------------------
fit <- list(loss = 2, lambdas = c(1, 0, -3, 0, 0.5), sample_indices = 1:20)
ic <- maxent_information_criteria(fit)

ok(ic$loglik == -40, "loglik is -m * loss")
ok(ic$k == 3L, "k counts the non-zero lambdas")
ok(ic$n_features == 5L, "n_features counts every feature")
ok(ic$nobs == 20L, "nobs is the number of presences actually used")
ok(ic$AIC == 2 * 3 - 2 * -40, "AIC = 2k - 2 loglik")
ok(abs(ic$AICc - (ic$AIC + (2 * 3 * 4) / (20 - 3 - 1))) < 1e-12, "AICc correction")
ok(abs(ic$BIC - (3 * log(20) + 80)) < 1e-12, "BIC = k log n - 2 loglik")

# k >= n - 1 leaves AICc undefined rather than negative
ic2 <- maxent_information_criteria(
  list(loss = 1, lambdas = rep(1, 12), sample_indices = 1:12))
ok(is.na(ic2$AICc), "AICc is NA when k + 1 >= n")
ok(is.finite(ic2$AIC) && is.finite(ic2$BIC), "AIC and BIC still defined there")

# a fit that did not converge to a finite loss must not produce criteria
ic3 <- maxent_information_criteria(
  list(loss = NaN, lambdas = c(1, 2), sample_indices = 1:5))
ok(all(is.na(c(ic3$loglik, ic3$AIC, ic3$BIC))), "non-finite loss gives NA criteria")

# ---- the identity, against the package ---------------------------------------
if (requireNamespace("maxentcpp", quietly = TRUE) &&
    requireNamespace("terra", quietly = TRUE)) {
  suppressPackageStartupMessages({
    library(terra)
    library(maxentcpp)
  })
  set.seed(1)
  r <- rast(nrows = 60, ncols = 60, xmin = 0, xmax = 10, ymin = 0, ymax = 10,
            nlyrs = 2)
  values(r) <- cbind(
    as.numeric(scale(runif(ncell(r)))) + rep(seq(-2, 2, length.out = 60), each = 60),
    as.numeric(scale(runif(ncell(r)))) + rep(seq(-2, 2, length.out = 60), times = 60)
  )
  names(r) <- c("v1", "v2")
  xy <- data.frame(longitude = runif(60, 3, 7), latitude = runif(60, 3, 7))

  f <- maxent_train_terra(r, xy, feature_types = c("linear", "quadratic", "hinge"),
                          n_hinges = 10L, max_iter = 500L)
  grids <- lapply(names(r), function(v) maxent_grid_from_terra(r[[v]], name = v))
  names(grids) <- names(r)
  raw <- maxent_grid_to_terra(
    maxent_project_raw(f$model, grids, feature_names = names(r)), crs = crs(r))
  raw_pres <- as.numeric(terra::extract(raw, as.matrix(xy))[[1]])

  ok(abs(sum(values(raw, mat = FALSE), na.rm = TRUE) - 1) < 1e-6,
     "raw output is a probability distribution over the cells")
  ok(abs(maxent_information_criteria(f)$loglik -
           sum(log(raw_pres), na.rm = TRUE)) < 1e-6,
     "loglik equals sum(log raw) at the presences")
} else {
  cat("skip maxentcpp identity check (package not installed)\n")
}

cat("all checks passed\n")
