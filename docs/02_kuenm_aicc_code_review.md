# 2. Reading `kuenm::kuenm_aicc()`

Source: [`marlonecobos/kuenm`](https://github.com/marlonecobos/kuenm), files
`R/kuenm_aicc.R`, `R/kuenm_ceval.R` and the helper `n_par()`. The relevant body,
verbatim except for the comments:

```r
kuenm_aicc <- function (occ, model, npar) {
  AIC.valid <- npar < nrow(occ)
  vals    <- na.omit(raster::extract(model, occ))           # (1)
  probsum <- sum(model[], na.rm = TRUE)                     # (2)
  LL      <- colSums(log(.Machine$double.eps + t(t(vals)/probsum)))   # (3)
  AICc    <- (2 * npar - 2 * LL) + (2 * npar * (npar + 1)/(nrow(occ) - npar - 1))
  AICc[AIC.valid == FALSE] <- NA                            # (4)
  AICc[is.infinite(AICc)]  <- NA
  delta.AICc <- (AICc - min(AICc, na.rm = TRUE))
  w.AIC      <- exp(-0.5 * delta.AICc) / sum(exp(-0.5 * delta.AICc), na.rm = TRUE)
  data.frame(AICc, delta.AICc, w.AIC, parameters = npar)
}
```

with

```r
n_par <- function(x) {
  lambdas <- x[1:(length(x) - 4)]          # drop the 4 footer lines
  countNonZeroParams <- function(x) if (strsplit(x, split = ", ")[[1]][2] != "0.0") 1
  sum(unlist(sapply(lambdas, countNonZeroParams)))
}
```

and, in `kuenm_ceval()`, the model handed to it:

```r
lbds    <- list.files(dir_names[i], pattern = ".lambdas", full.names = TRUE)
par_num <- n_par(readLines(lbds))
mods    <- list.files(dir_names[i], pattern = "*.asc$", full.names = TRUE)
mod     <- raster::raster(mods)
aicc    <- kuenm_aicc(occ = oc, model = mod, npar = par_num)
```

`oc` is the *joint* occurrence set (all records), and `mod` is the raw
prediction of the model fitted to all of them over the calibration area. The
partial ROC and omission rate in the same loop use a *different* object: the
model fitted to training data only, evaluated against held-out test data.

The formula is Warren & Seifert (2011) and, given section 1, the log-likelihood
line is the right log-likelihood. The problems are in the four marked places.

## (1) `LL` and `n` come from different samples

`vals` is `na.omit(extract(model, occ))`: occurrences that fall on an NA cell of
the prediction are dropped, so `LL` is a sum over `m' <= nrow(occ)` terms. The
small-sample correction two lines below uses `nrow(occ)`, all of them.

For a single model this is a minor inconsistency. In a calibration grid it is
not, because kuenm's candidate models differ in their **set of environmental
predictors**, and different predictor sets have different NA masks: a candidate
that includes a layer with a coastal gap loses the occurrences in that gap, and
its `LL` has fewer terms than a candidate without that layer. Log-likelihoods
over different data sets are not comparable, and the difference of two such
numbers is not a likelihood ratio. Nothing warns the user; the column is
populated and looks like the others.

The fix is cheap and belongs upstream of the fitting, not in the AICc function:
extract all candidate layers once, take `complete.cases()`, and fit every
candidate to that one presence set. In the sweep in
[`04_empirical_evidence.md`](04_empirical_evidence.md) this makes `n_used`
constant within each species by construction (115, 112, 143, 114, 91).

## (2) `probsum` makes AICc a property of model x domain

`probsum <- sum(model[], na.rm = TRUE)` renormalises the raw surface over
whatever raster was passed in. That is the correct thing to do — it makes the
extracted values a probability distribution — but it also means the value of the
AICc depends on the raster:

- change M and `Z` changes, so every `log q(x_i)` changes;
- change the resolution and both the number of cells and the per-cell
  probability change;
- hand it a projection area larger than the training background and the
  normaliser is over cells the model was never fitted on.

None of this is an error inside one calibration run, where all candidates share
the raster. It does mean an AICc value is meaningless as a reported number: it
is comparable only within the calibration setup that produced it, and two
studies' AICc values, or the same species' AICc under two M hypotheses, cannot
be put side by side. Since choosing M is itself one of the decisions people use
AICc to defend, this is worth stating explicitly.

## (3) `.Machine$double.eps` inside the logarithm

`log(.Machine$double.eps + p)`. When the model assigns a presence a probability
that underflows to zero, its contribution is `log(2.2e-16) = -36.04` instead of
`-Inf`. The floor is not a numerical safeguard of the usual kind — it does not
approximate the true value, it replaces an infinitely bad fit with a merely bad
one. A model that fails to explain some of the data ranks by how many such
points it has, times 36, rather than being excluded. With `m` in the tens, a
handful of such points is a difference of a few hundred AICc units, larger than
any difference the criterion is meant to resolve.

## (4) Complex candidates are dropped, not penalised

`AICc[npar >= nrow(occ)] <- NA`, and the `is.infinite` line removes the
remaining `npar = nrow(occ) - 1` case where the denominator is zero. Whatever
the merits of AICc, this is not a penalty: models above the parameter budget
leave the table. With hinge and threshold features enabled — kuenm's own
recommended grid includes them — `npar` reaches the tens easily, and in the
small-sample regime where AICc rather than AIC is being used, the censoring is
not random. It removes the complex end of the grid before the criterion runs,
so the reported "AICc surface" over feature classes and regularization
multipliers is a surface over the survivors.

`delta.AICc` and `w.AIC` are then computed relative to `min(AICc, na.rm = TRUE)`
of that censored set, and the model weights sum to one over it, which gives the
survivors a spurious appearance of exhaustiveness.

## Summary of the code review

None of the four is a coding mistake in the sense of a bug report: the function
does what Warren & Seifert (2011) describe. Three of them (1, 2, 4) are
consequences of applying a likelihood-based criterion to objects that were not
constructed to share a likelihood's requirements — the same data, the same
reference measure, the same parameter budget — and the fourth (3) is a
convenience that quietly bounds the badness of a bad fit.
