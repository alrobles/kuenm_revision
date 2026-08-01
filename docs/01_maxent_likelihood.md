# 1. The likelihood MaxEnt actually optimises

Before criticising an AICc one has to know whether the `L` in `-2 log L` exists.
It does. This section derives it, locates it in the source of a MaxEnt
implementation, and verifies the identity numerically.

## 1.1 The model

MaxEnt fits a Gibbs distribution over the cells of the calibration area M. With
features `f_j` and weights `lambda_j`,

```
q(x) = exp( sum_j lambda_j f_j(x) ) / Z,     Z = sum_{x in M} exp( sum_j lambda_j f_j(x) )
```

`q` is a probability distribution over **cells**: it sums to one over M. The
presences are treated as an i.i.d. sample of size `m` from `q`, so

```
log L = sum_{i=1..m} log q(x_i)
      = sum_i sum_j lambda_j f_j(x_i)  -  m log Z
      = m * ( sum_j lambda_j Ehat_j  -  log Z )
```

where `Ehat_j` is the empirical mean of feature `j` over the presences (what
MaxEnt calls the *sample expectation*). The fitting objective is the negative of
this per presence, plus an L1 penalty:

```
loss     = -(1/m) log L = log Z - sum_j lambda_j Ehat_j
objective = loss + sum_j beta_j |lambda_j|
```

Therefore, for any converged fit,

```
loglik = -m * loss
```

The penalty is part of the objective, not of `loss`, so `loss` is the
unpenalised mean negative log-likelihood evaluated at the penalised estimates.
That distinction matters in [`03_statistical_objections.md`](03_statistical_objections.md).

## 1.2 Where it is in the code

From [`maxentcpp`](https://github.com/alrobles/maxentcpp),
`src/cpp/include/maxent/featured_space.hpp`:

```cpp
/**
 * @brief Negative log-likelihood loss.
 * loss = getN1() + log(densityNormalizer)
 * getN1() = -sum_j lambda_j * sampleExpectation_j + linearPredictorNormalizer
 */
double get_loss() const {
    double n1 = linear_predictor_normalizer_;
    for (const auto& f : features_)
        n1 -= f->lambda() * f->sample_expectation();
    return n1 + std::log(density_normalizer_);
}
```

`linear_predictor_normalizer_` is `max_i lp(i)`, subtracted before the `exp()`
for numerical stability and added back here; `density_normalizer_` is the sum of
the shifted exponentials. Together they are `log Z`, so the function returns
exactly `log Z - sum_j lambda_j Ehat_j`. The same file has, separately:

```cpp
/** Sum of L1 regularization terms. */
double get_l1_reg() const { ... }

/** Shannon entropy H = -sum_i p_i * log(p_i), cached. */
double get_entropy() const { ... }
```

These are three different quantities and only the first is a log-likelihood.
The entropy is a property of the fitted distribution, not of the data, and the
log-loss reported by the evaluation helpers is a classification metric over
presence/background labels — neither is `-2 log L`. Java MaxEnt writes the same
three numbers into the `.lambdas` file footer, which is why the confusion is
easy to make.

## 1.3 Numerical verification

`R/verify_likelihood_identity.R` in this repository fits a small model and
checks two things:

```r
raw <- maxent_project_raw(fit$model, grids, feature_names = names(r))
sum(values(raw), na.rm = TRUE)                 # == 1, up to 1e-6
sum(log(extract(raw, xy)))  ==  -m * fit$loss  # up to 1e-6
```

Both hold. The raw output *is* the fitted density over the cells, and the
log-likelihood is the sum of its logarithm at the presences. This is the
quantity Warren & Seifert (2011) proposed and the one ENMeval and kuenm compute
from the `.lambdas` file and the raw raster.

## 1.4 What the likelihood is a likelihood *of*

Three properties follow directly from the definition and are used repeatedly in
the rest of this revision.

**It is defined relative to M.** `Z` sums over the cells of the calibration
area. Change M, the extent, or the resolution and every `log q(x_i)` changes,
because the normaliser changes. A log-likelihood, and any AIC built from it, is
a property of *model and domain jointly*.

**It is a distribution over cells, not over environments.** Two implementations
can both report "a likelihood" and be on different reference measures — a Gibbs
density over grid cells and, say, a density over two environmental axes are not
comparable, and their information criteria cannot be differenced. Cross-method
comparison needs a criterion defined on the data, not on the fitted measure.

**It is conditional on `m`.** The multinomial form above conditions on the
number of presences, so `m` must be identical across the models being compared.
If two candidates drop different occurrences — because their predictor layers
have different NA masks — their likelihoods are over different data sets and
their difference is not a likelihood ratio. This is failure mode 1 in
[`02_kuenm_aicc_code_review.md`](02_kuenm_aicc_code_review.md).
