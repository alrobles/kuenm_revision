# A revision of the AICc model-selection protocol in kuenm

kuenm (Cobos, Peterson, Barve & Osorio-Olvera 2019, *PeerJ* 7:e6281) is the most
widely used implementation of the calibrate-then-select workflow for MaxEnt
ecological niche models. Candidate models are filtered by partial ROC
significance, then by omission rate, and the survivors are ranked by
`delta AICc < 2`, with AICc computed as in Warren & Seifert (2011).

This repository is a code-level revision of the third leg of that protocol. It
is not an argument that information criteria have no place in niche modelling,
and it does not touch the significance or omission legs, which do use held-out
data. It asks one narrow question — *is the AICc that kuenm computes the
quantity the protocol assumes it is?* — and answers it by reading the source,
deriving the likelihood it depends on, and measuring the consequences on a
five-species grid of 360 fitted models.

## What the revision finds

**0. The short version.** Two decisions have been travelling under one
criterion: *how complex should the model be, given the variables* (which is what
Warren & Seifert tested, and where AICc is a defensible heuristic), and *which
variables, features and method should the model use* (which nobody tested, and
where the likelihood is not even over the same data). kuenm's `delta AICc < 2`
leg makes the second decision with evidence from the first.

**1. MaxEnt does have an exact likelihood.** It is not a heuristic loss. For a
Gibbs distribution `q(x) = exp(sum_j lambda_j f_j(x)) / Z` over the cells of the
calibration area, the quantity MaxEnt minimises during fitting is the mean
negative log-likelihood of the presences under `q`, so

```
loglik = -m * loss
```

with `m` the number of presences actually used. [`docs/01_maxent_likelihood.md`](docs/01_maxent_likelihood.md)
derives this from the C++ source of [`maxentcpp`](https://github.com/alrobles/maxentcpp)
and verifies it numerically: `sum(log(raw))` at the presences equals `-m * loss`
to 1e-6, and the raw surface sums to 1 over the cells. This is the Warren &
Seifert likelihood, and on this point kuenm is right.

**2. Four of the problems are properties of the code, not opinions about it.**
[`docs/02_kuenm_aicc_code_review.md`](docs/02_kuenm_aicc_code_review.md) reads
`kuenm::kuenm_aicc()`, `n_par()` and the calling loop in `kuenm_ceval()`:

| # | what the code does | consequence |
| --- | --- | --- |
| 1 | `LL` sums over `na.omit(extract(model, occ))`, the correction uses `nrow(occ)` | likelihood and sample size come from different samples; candidates with different variable sets have different NA masks, so their likelihoods are over different data |
| 2 | the normaliser is `sum(model[], na.rm = TRUE)` of the raster passed in | AICc is a property of model x domain: it moves with M, extent and resolution |
| 3 | `log(.Machine$double.eps + p)` | a presence the model gives probability zero contributes about -36 instead of `-Inf` |
| 4 | `AICc[npar >= nrow(occ)] <- NA` | complex candidates are discarded rather than penalised, precisely in the small-sample regime AICc exists for |

**3. Two are statistical.** [`docs/03_statistical_objections.md`](docs/03_statistical_objections.md):
AICc is computed in-sample on the model fitted to *all* occurrences while the
two filters before it use the training-only fit and held-out data, so the final
tiebreaker is the only unvalidated criterion and is applied to a data-dependent
subset (which is not what the `delta < 2` rule is calibrated for); and
`k` = non-zero lambdas is the lasso-df convention *for a fixed penalty* (Zou,
Hastie & Tibshirani 2007), while kuenm sweeps the regularization multiplier
itself, so raising it lowers `k` and shrinks the very lambdas at which the
likelihood is evaluated. Muscarella et al. (2014) state the caveat in the
ENMeval paper itself.

**4. The criterion was validated on one axis and is being used on three.**
[`docs/05_what_warren_actually_validated.md`](docs/05_what_warren_actually_validated.md)
reads the source of the criterion. Warren & Seifert (2011) varied **only the
regularization multiplier**, with the same 22 predictors and the default feature
classes in every candidate, on localities simulated from a Maxent model **with
no spatial bias**, and compared AICc against random-split AUC. They say of their
own criterion: "We therefore make no attempt to justify AICc and BIC from first
principles", and they warn that hinge features "are likely to be penalized more
severely by information criteria". kuenm ranks a grid that crosses feature
classes x regularization multipliers x **variable sets** with that criterion. A
fixed variable set is precisely what guarantees every candidate's likelihood is
computed over the same localities, so the code problem in row 1 above exists
only because the method left the axis it was validated on.

**5. It changes the answer.** [`docs/04_empirical_evidence.md`](docs/04_empirical_evidence.md)
uses 5 species x 72 temperature-precipitation pairs fitted with a fixed presence
set, fixed features and fixed beta, cross-validated on spatial blocks:

| dataset | TSS winner | `tss_cv` | its AIC rank | AIC winner | `tss_cv` | delta AICc |
| --- | --- | --- | --- | --- | --- | --- |
| *Sciurus carolinensis* | bio07 x bio14 | 0.41 | 44 / 72 | bio01 x bio19 | 0.33 | 46 |
| *Pinus flexilis* | bio10 x bio15 | 0.65 | 11 / 72 | bio10 x bio17 | 0.55 | 31 |
| *Pinus strobiformis* | bio01 x bio18 | 0.78 | 32 / 72 | bio04 x bio14 | 0.64 | 241 |
| *Pinus pungens* | bio10 x bio15 | 0.79 | 2 / 72 | bio10 x bio18 | 0.72 | 3 |
| *Pinus rigida* | bio01 x bio17 | 0.75 | 5 / 72 | bio05 x bio17 | 0.73 | 8 |

A `delta AICc < 2` filter discards the best-discriminating pair in all five.
The criteria are not orthogonal — Spearman between `tss_cv` and `-AIC` is 0.36
to 0.75 — they simply have different argmaxes, which is what should be expected
of a criterion that measures how well a density concentrates on the presence
cells versus one that measures whether the score separates presences from
absences the model has not seen.

## What to do instead

Nothing exotic. Rank by a criterion evaluated out of sample on the quantity you
actually need. If the models are to be projected — to other times, other
regions, other grids — that quantity is discrimination, not fit, so
cross-validated TSS (or AUC, or the omission rate kuenm already computes)
answers the question the AICc leg was being asked to answer. Keep the
information criteria as diagnostics, and only compare them across candidates
that share the presence set, the cell set and the penalty.

Keep AICc where it was validated. If the decision is *how strongly to
regularize*, with the variable set and the feature classes held fixed, Warren &
Seifert's simulation is evidence in its favour — including for transfer to
another time period, which is the use case where a merely discriminative model
is least sufficient.

If you do report AICc:

- fix the presence set across candidates *before* fitting anything, so `m` is
  constant;
- state the calibration area and resolution alongside the value, because it is
  a property of both;
- do not compare it across fitting methods whose likelihoods live on different
  reference measures (a Gibbs density over grid cells is not a density over
  environmental axes);
- do not compare it across regularization multipliers using `k` = non-zero
  lambdas as if it were degrees of freedom.

## Layout

```
NEXT.md                               what is settled, and the open questions
docs/01_maxent_likelihood.md          the likelihood MaxEnt actually optimises
docs/02_kuenm_aicc_code_review.md     line-by-line reading of kuenm_aicc()
docs/03_statistical_objections.md     penalised estimates, k, and the filter chain
docs/04_empirical_evidence.md         5 species x 72 pairs: what AICc would have picked
docs/05_what_warren_actually_validated.md   the scope of the original validation
R/maxent_information_criteria.R       loglik/AIC/AICc/BIC from a maxentcpp fit
R/verify_likelihood_identity.R        numerical check of loglik = -m * loss
analysis/compare_tss_aic.R            regenerates the tables and figures in docs/04
data/*_maxent_model_selection.csv     the 360 fitted models
```

`data/` comes from [`alrobles/spa_1000_sp`](https://github.com/alrobles/spa_1000_sp),
where the sweep is run (steps 20 and 25 of that pipeline, Beyer2020 palaeoclimate,
one M per species).

## References

- Cobos, M.E., Peterson, A.T., Barve, N. & Osorio-Olvera, L. (2019) kuenm: an R
  package for detailed development of ecological niche models using Maxent.
  *PeerJ* 7:e6281.
- Muscarella, R., Galante, P.J., Soley-Guardia, M., Boria, R.A., Kass, J.M.,
  Uriarte, M. & Anderson, R.P. (2014) ENMeval: an R package for conducting
  spatially independent evaluations and estimating optimal model complexity for
  Maxent ecological niche models. *Methods in Ecology and Evolution* 5:1198-1205.
- Phillips, S.J., Anderson, R.P. & Schapire, R.E. (2006) Maximum entropy
  modeling of species geographic distributions. *Ecological Modelling*
  190:231-259.
- Radosavljevic, A. & Anderson, R.P. (2014) Making better Maxent models of
  species distributions: complexity, overfitting and evaluation. *Journal of
  Biogeography* 41:629-643.
- Velasco, J.A. & Gonzalez-Salazar, C. (2019) Akaike information criterion
  should not be a "test" of geographical prediction accuracy in ecological niche
  modelling. *Ecological Informatics* 51:1-9.
- Warren, D.L. & Seifert, S.N. (2011) Ecological niche modeling in Maxent: the
  importance of model complexity and the performance of model selection
  criteria. *Ecological Applications* 21:335-342.
- Zou, H., Hastie, T. & Tibshirani, R. (2007) On the "degrees of freedom" of the
  lasso. *Annals of Statistics* 35:2173-2192.
