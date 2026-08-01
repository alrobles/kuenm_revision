# 5. What Warren & Seifert (2011) actually validated

The AICc in kuenm is not kuenm's invention: `kuenm_aicc()` implements the
criterion of Warren & Seifert (2011), and Cobos et al. cite them for it. So the
question of whether the protocol is warranted reduces, in part, to what that
paper established. Reading it closely, the answer is narrower than the use it
now supports — and the authors say so themselves.

## 5.1 The experiment

| | Warren & Seifert (2011) |
| --- | --- |
| truth | a Maxent model fitted to real occurrences of 51 Californian species, at 10 levels of `beta` |
| data | 100 and 1000 localities **simulated from that model**, sampled proportional to raw suitability, **with no spatial bias** |
| Maxent settings | `addsamplestobackground` **disabled** (required for consistency under unbiased sampling); all other settings default |
| predictors | 22 layers (19 bioclim + slope, altitude, vegetation), **the same set in every candidate** |
| feature classes | **default, not varied** |
| what varies across candidates | **`beta` only**, 10 values from 1 to 19 |
| criteria compared | AICc, BIC, AUC_train, AUC_test, AUC_diff (random 20% split) |
| what "better" means | similarity of the inferred suitability surface to the true one: `I`, `RR` (present), `M` (variable importance), `I_Proj`, `RR_Proj` (projected to a future climate), plus recovery of the true number of parameters |
| result | AICc and BIC beat all three AUC criteria on nearly every metric, with the advantage largest at N = 100 |

Their likelihood is defined in one sentence of the Methods, and it is the one
`kuenm_aicc()` implements:

> "These metrics are assessed by standardizing raw scores for each ENM so that
> all scores within the geographic space sum to 1 and then calculating the
> likelihood of the data given each ENM by taking the product of the suitability
> scores for each grid cell containing a presence. **Both training and test
> localities are used in calculating likelihoods.**"

## 5.2 Their own disclaimers

The paper is unusually careful about the status of the criterion, and the
caveats have not travelled with the method:

> "We acknowledge that the use of AICc and BIC here is somewhat at odds with
> common practice for these criteria (Burnham and Anderson 2002); rather than
> specifying a set of models a priori, we simply specify a range of levels of
> complexity and allow the Maxent algorithm to control parameterization of the
> models. This is therefore still an AM approach to model construction, but with
> the addition of model selection heuristics from the DM literature. **We
> therefore make no attempt to justify AICc and BIC from first principles.**
> Instead, we simply focus on testing their utility as alternative heuristics."

> "Some of these functions may involve many more parameters than others (e.g.,
> hinge features as compared to linear features), and as such **are likely to be
> penalized more severely by information criteria.**"

> "Although it may be premature to suggest that these methods replace the more
> traditional model selection methods used with Maxent, the current study makes
> a clear case for their inclusion in the Maxent modeler's toolbox."

An explicitly unjustified heuristic, validated on one axis, recommended as an
addition to a toolbox, becomes in kuenm a filter with a numerical threshold
(`delta AICc < 2`) and Akaike weights.

## 5.3 The five gaps

**(a) One axis was validated; kuenm uses three.** Warren & Seifert varied only
`beta`. kuenm's calibration grid crosses feature classes x regularization
multipliers x **variable sets**, and ranks all of it by one AICc column. The
paper contains no test of AICc as a way to choose *which variables* enter a
model, and it explicitly warns that comparisons *across feature classes* are
biased by the parameter count. Both of those axes are in kuenm's grid.

**(b) A fixed variable set is what makes the likelihoods comparable.** With 22
layers in every candidate, every candidate has the same NA mask, so every
likelihood is a sum over the same localities and `m` is the same number in every
AICc. Vary the variable set and that guarantee is gone: `na.omit()` inside
`kuenm_aicc()` silently changes the sample from candidate to candidate
(objection 1 of [`02`](02_kuenm_aicc_code_review.md)). The bug is only a bug
because the method was moved off the axis it was validated on.

**(c) The truth was a Maxent model.** By construction the candidate family
contains the data-generating model, with the same features and the same 22
variables; the only thing to recover is its complexity. That is the best case
for an information criterion, and it is what makes the headline metric — "does
the criterion recover the true number of parameters?" — meaningful. With real
data no candidate is true, the parameter count of the truth does not exist, and
`delta AICc < 2` is being read as if it were an interval on a quantity that has
no referent.

**(d) The simulated data are i.i.d.; real occurrence data are not.** The
likelihood is a product over presence cells, so it assumes the presences are an
independent sample from the fitted density. Warren & Seifert's are, exactly:
they sampled from the true raster "with no spatial bias", and had to disable
`addsamplestobackground` for consistency. Real occurrence records are spatially
clustered and sampling-biased, and clustering inflates the likelihood of sharp,
narrow surfaces — the pseudo-replication goes in the direction of favouring
overfitted models, which is the failure the criterion is there to prevent. The
paper cites this concern (Veloz 2009; Radosavljevic & Anderson, then a personal
communication) as a reason to distrust *randomly withheld test data*, and it
applies with equal force to a likelihood computed on the training localities.

**(e) The alternatives it beat were random-split AUC.** AUC_train, AUC_test and
AUC_diff on a random 20% split, in the same region, from an unbiased simulation.
AICc beating those is not AICc beating spatially blocked cross-validation, which
did not appear in the comparison; Radosavljevic & Anderson (2014) later showed
that spatial partitioning selects different, simpler models than random
partitioning. "Information criteria beat the alternatives" is true of the
alternatives that were tested.

**(f) In kuenm the criterion re-consumes the test data.** Warren & Seifert used
training *and* test localities in the likelihood, which is harmless in a
simulation study with no protocol attached. kuenm inherits it: `kuenm_ceval()`
passes `occ.joint` to `kuenm_aicc()`, and evaluates it on the model in the
`M_*_all` folder — the fit to all occurrences. The partial ROC and omission
legs, in the same loop, use `occ.test` against the model in the `M_*_cal`
folder. So the protocol's final tiebreaker scores a *different fitted model*
in-sample on data that the previous two legs had treated as independent. The
independence of the test set is spent twice.

## 5.4 What survives, and it is not nothing

Within one method, one variable set, one feature class, and a correctly
specified family, choosing the regularization multiplier by AICc gave better
estimates of the true suitability surface — including when the model was
projected to another time period (`I_Proj`, `RR_Proj`) — than choosing it by
training AUC, test AUC or their difference. That is a real result, and for
anyone who tunes `beta` it is the best evidence available.

Note that it is also evidence about the target we care about here. A study that
computes suitability through time needs the *values* of the surface, not only
its ability to rank presences above absences, and Warren & Seifert's
transferability metrics are closer to that target than TSS is. Their result is
the strongest argument in favour of an information criterion in this
application, and it is fair to say so.

What it does not license is the step kuenm takes and the step our sweep would
be taking if it ranked on AIC: using the criterion to choose **between
structurally different candidates** — different variables, different feature
classes — on **spatially biased real data**, where the family does not contain
the truth, the likelihoods are not over the same localities, and the parameter
count is not comparable across the axes being crossed.

## 5.5 The distinction that resolves it

Two different decisions have been travelling under one criterion:

| decision | validated by Warren & Seifert? | what to use |
| --- | --- | --- |
| how complex should the model be, given the variables? (`beta`, feature classes) | yes, on simulated unbiased data from a correctly specified family | AICc is a defensible heuristic; spatially blocked CV is the modern alternative and was never compared against it |
| which variables should the model use? | no | out-of-sample discrimination on held-out spatial blocks |
| which of two *methods* is better? (MaxEnt vs an envelope) | no, and it cannot be: the likelihoods are on different reference measures | a criterion defined on the data, not on the fitted measure |

Our sweep is the second and third rows: `beta` and the feature classes are
fixed, only the variable pair changes, and the same grid has to be ranked for
two methods whose likelihoods are not on a common scale. On both rows the
Warren & Seifert result gives no warrant, which is why the ranking is by
cross-validated TSS and the information criteria stay as diagnostics — and why
[`04`](04_empirical_evidence.md) shows the two criteria picking different
models in five species out of five.
