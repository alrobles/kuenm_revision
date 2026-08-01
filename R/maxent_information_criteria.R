# Information criteria for a maxentcpp fit.
#
# maxentcpp does not compute AIC or BIC, but it does expose the quantity they
# need. `maxent_fit()` returns `loss`, documented in featured_space.hpp as
#
#   loss = linearPredictorNormalizer - sum_j lambda_j * sampleExpectation_j
#          + log(densityNormalizer)
#
# which is exactly the mean negative log-likelihood of the presence samples
# under the Gibbs distribution the model puts on the background cells:
#
#   q(x) = exp(lambda . f(x)) / sum_{cells} exp(lambda . f(cell))
#   loss = -(1/m) sum_i log q(x_i)      =>   loglik = -m * loss
#
# (verified numerically against `maxent_project_raw()`, whose values sum to 1
# over the background: sum(log raw at the presences) == -m * loss).
#
# This is the likelihood Warren & Seifert (2011) use for MaxEnt AICc, and what
# ENMeval reports. Three caveats that belong in the manuscript:
#
#   1. it is the likelihood of the presences under a distribution over the
#      *cells of M*, so it only compares models that share M, the grid and the
#      presence set. A MaxEnt AIC and an ellipsoidal-envelope AIC are not on a
#      common scale: the latter is a density on the environmental axes, this one
#      is a discrete distribution over space;
#   2. the lambdas are L1-penalised (beta_multiplier), so they are not maximum
#      likelihood estimates and `k` = number of non-zero lambdas is a
#      convention (the lasso degrees-of-freedom result of Zou et al. 2007),
#      not a derived degrees of freedom;
#   3. with hinge features `k` can exceed the number of presences, which makes
#      AICc undefined; it is returned as NA in that case.
#
# For those reasons the sweep in data/ selects on cross-validated TSS and carries
# these columns as diagnostics only. See docs/01_maxent_likelihood.md.
#
# Taken from alrobles/spa_1000_sp (analysis/R/maxent_likelihood.R).

maxent_information_criteria <- function(fit) {
  loss <- fit$loss
  lambdas <- fit$lambdas
  nobs <- length(fit$sample_indices)
  if (!is.finite(loss) || is.null(lambdas) || nobs < 1L) {
    return(list(loglik = NA_real_, k = NA_integer_, n_features = NA_integer_,
                nobs = nobs, AIC = NA_real_, AICc = NA_real_, BIC = NA_real_))
  }

  loglik <- -nobs * loss
  k <- sum(lambdas != 0)
  aic <- 2 * k - 2 * loglik
  aicc <- if (nobs - k - 1 > 0) aic + (2 * k * (k + 1)) / (nobs - k - 1) else NA_real_

  list(
    loglik = loglik,
    k = as.integer(k),
    n_features = length(lambdas),
    nobs = as.integer(nobs),
    AIC = aic,
    AICc = aicc,
    BIC = k * log(nobs) - 2 * loglik
  )
}
