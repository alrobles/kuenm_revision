# State of the revision, and what is still open

Written for whoever picks this up next — human or another agent. Sections 1 and
2 are what is settled and how to re-run it; section 3 is the list of open
questions, each with the check that would answer it.

## 1. Settled

| claim | where | status |
| --- | --- | --- |
| MaxEnt has an exact likelihood, `loglik = -m * loss` | `docs/01`, `R/verify_likelihood_identity.R` | derived from the C++ source and verified numerically to 1e-6 |
| `kuenm_aicc()` sums `LL` over `na.omit(...)` but corrects with `nrow(occ)` | `docs/02` (1) | read from the source |
| its AICc is a property of model **x domain** (the normaliser is the raster) | `docs/02` (2) | read from the source |
| `log(eps + p)` floors a zero-probability presence at about -36 | `docs/02` (3) | read from the source |
| `npar >= nrow(occ)` candidates are dropped, and the weights renormalise over the survivors | `docs/02` (4) | read from the source |
| the AICc leg scores the `M_*_all` fit on `occ.joint`, the other two legs score the `M_*_cal` fit on `occ.test` | `docs/05` (f) | read from `kuenm_ceval()` |
| Warren & Seifert varied `beta` only, fixed 22 predictors, default features, spatially unbiased simulated data, and disclaim first principles | `docs/05` | read from the paper |
| on 5 species x 72 pairs, TSS and AIC never pick the same model, and `delta AICc < 2` discards the TSS winner in all five | `docs/04`, `analysis/compare_tss_aic.R` | measured |

## 2. Reproducing

```
Rscript analysis/compare_tss_aic.R        # tables + figures/tss_vs_aic.png, needs base R only
Rscript R/verify_likelihood_identity.R    # algebra always; the identity needs maxentcpp + terra
```

`maxentcpp` is at <https://github.com/alrobles/maxentcpp> (`R CMD INSTALL`, needs
Rcpp and RcppEigen). The sweep that produced `data/` lives in
<https://github.com/alrobles/spa_1000_sp> (steps 20 and 25, `hpc/spa_maxent.job`
and `hpc/spa_nicher.job`); the columns are documented in
`docs/NICHER_MODEL_SELECTION.md` of that repository.

## 3. Open questions

Ordered by how much they would change the conclusion.

### 3.1 Does the disagreement grow when `beta` and the feature classes vary?

Our grid fixes both, which is the *mildest* possible setting for AICc, and the
two criteria still never agree on the winner. Section 3.2 of `docs/03` predicts
the disagreement should widen when the regularization multiplier is swept,
because `k` = non-zero lambdas then confounds dimension with shrinkage.

**Check.** Re-run one species over `beta in {0.5, 1, 2, 4, 8}` x feature classes
{L, LQ, LQH} x the 72 pairs (1080 fits, minutes on the cluster), and report the
same table: TSS winner, its AIC rank, `delta AICc`. Prediction: the AIC winner
moves systematically to the high-`beta`, low-`k` corner while the TSS winner does
not.

### 3.2 How much AICc is pure sample mismatch?

Objection (1) is a mechanism, not yet a magnitude. Inside one calibration grid,
how many AICc units of the spread between candidates come only from candidates
having different `m` because their layers have different NA masks?

**Check.** Two runs of the same grid: one as kuenm does it, one with the
presence set fixed by `complete.cases()` over all candidate layers beforehand.
The difference in `delta AICc` per candidate is the artefact. Pines with coastal
or high-elevation gaps are the informative case; a species with no NA cells in
any candidate layer is the null control.

### 3.3 Does AICc survive spatially biased sampling?

The likelihood is a product over presence cells, valid for the i.i.d. sample
Warren & Seifert simulated and not for clustered real records. The claim in
`docs/05` (d) — that clustering favours sharp, overfitted surfaces — is an
argument, not a measurement.

**Check.** Replicate their design (truth = a Maxent model, sample from the raw
surface) but add a sampling-bias layer, e.g. probability proportional to
suitability x accessibility, and repeat the criterion comparison. Report the
same performance metrics against the known truth. Prediction: AICc's advantage
over the AUC criteria shrinks as bias increases, and its selected `k` rises.

### 3.4 The missing cell of their Figure 2: AICc vs *spatially blocked* CV

Warren & Seifert compared AICc against random-split AUC only, and Radosavljevic
& Anderson (2014) later showed spatial partitioning selects different models.
Nobody has run the comparison that matters here.

**Check.** Same simulation, criteria = {AICc, BIC, AUC_test random split, AUC on
spatial blocks, TSS on spatial blocks}, scored on `I`, `RR`, `M`, `I_Proj`,
`RR_Proj`. This is the single most useful experiment in this list: it is the
direct test of whether our choice of criterion is better than theirs *on their
own target*, and it can be done entirely in simulation, with no new data.

### 3.5 What is the effective number of parameters of an L1 MaxEnt fit?

`k` = non-zero lambdas is the lasso convention for a fixed penalty. For MaxEnt
with data-generated hinge features and a per-feature penalty
`beta * sigma_j / sqrt(m)`, nobody has estimated the actual degrees of freedom.

**Check.** Estimate df by the covariance penalty, `df = sum_i Cov(yhat_i, y_i) /
sigma^2`, via a parametric bootstrap over resampled presences, and plot it
against the non-zero count across `beta`. If the two diverge — likely, since the
feature set is chosen from the data — the AICc penalty is misspecified in a way
that depends on the axis kuenm sweeps.

### 3.6 Does the fix change kuenm's published examples?

The package ships an example dataset (`aame`). Patching `kuenm_aicc()` to use
`nrow(vals)` instead of `nrow(occ)`, and to keep `-Inf` instead of the `eps`
floor, is a five-line change.

**Check.** Run the vignette's calibration with the stock and the patched
function and compare the selected models. If the selection is unchanged on their
example, that belongs in the write-up as honestly as the cases where it changes;
if it changes, it is an issue worth opening upstream at
<https://github.com/marlonecobos/kuenm>.

### 3.7 Is there a criterion that *is* comparable across methods?

The reason we rank by TSS is not only that it is out of sample: it is defined on
the data, so it compares a MaxEnt fit against an ellipsoidal envelope, whose
likelihood lives on a different reference measure. But TSS needs a threshold and
pseudo-absences, both arbitrary.

**Check.** Evaluate proper scoring rules on a common footing — the held-out
log-score of each method's *normalised* surface over the same cell set, and the
continuous Boyce index, which needs no threshold. If the ranking of the 72 pairs
under a held-out log-score matches the TSS ranking, that is a stronger criterion
than either, and it removes the threshold objection.

### 3.8 What does ENMeval do now?

ENMeval's `calc.aicc()` is the sibling implementation and has been revised more
than once since 2014.

**Check.** Diff the current ENMeval implementation against `kuenm_aicc()` on the
four code points of `docs/02`. If ENMeval fixed any of them, the fix and its
rationale are citable, and the disagreement between two widely used packages
computing "the same" AICc is itself a result.

## 4. Things deliberately not claimed

- That AICc is invalid for MaxEnt in general. It is a defensible heuristic for
  choosing `beta` with everything else fixed, which is what was validated.
- That AIC and discrimination are uncorrelated. In our grid Spearman is 0.36 to
  0.75; the disagreement is at the argmax, not in the ranking as a whole.
- That kuenm's partial ROC and omission legs have a problem. They use held-out
  data and are not part of this revision.
- Anything about sample sizes, taxa, or feature classes outside the five species
  in `data/`.
