# 4. What AICc would have selected

## 4.1 The grid

Five single-species datasets, 72 candidate models each, 360 fits in total. Each
candidate is one temperature x one precipitation bioclimatic variable of
Beyer2020 (9 x 8; the pairs temperature-temperature and
precipitation-precipitation are excluded as uninterpretable), fitted with
[`maxentcpp`](https://github.com/alrobles/maxentcpp) inside one species-specific
calibration area M.

The grid is deliberately *milder* than kuenm's:

| | this grid | kuenm's calibration grid |
| --- | --- | --- |
| feature classes | fixed (linear, quadratic, hinge) | swept |
| regularization multiplier | fixed | swept |
| predictor set | swept (72 pairs) | swept |
| presence set | fixed before fitting, `complete.cases()` on all candidate layers | per candidate, after `na.omit()` |

So objections 3.1-3.2 (penalised estimates, `k` across penalties) barely apply
here, and objection 2.1 (different `m` per candidate) is removed by
construction: `n_used` is a single value per species (115, 112, 143, 114, 91).
What remains is the clean comparison — same data, same domain, same estimator —
between ranking by in-sample likelihood and ranking by out-of-sample
discrimination.

Discrimination is measured as TSS = sensitivity + specificity - 1, against
pseudo-absences drawn inside the same M, equal in number to the presences,
excluding occupied cells, on 4 spatial blocks with a fixed seed. `tss_cv` is the
mean over the held-out blocks; the tables also carry the in-sample TSS, which is
not used for ranking.

Reproduce with:

```
Rscript analysis/compare_tss_aic.R
```

## 4.2 Result

```
               species n_models n_used k_min k_max    tss_winner tss_best
1 Sciurus carolinensis       72    115     5    13 bio07 x bio14    0.412
2       Pinus flexilis       72    112     4    13 bio10 x bio15    0.650
3   Pinus strobiformis       72    143     5    18 bio01 x bio18    0.785
4        Pinus pungens       72    114     4    16 bio10 x bio15    0.791
5         Pinus rigida       72     91     6    16 bio01 x bio17    0.746
  tss_aic_rank    aic_winner aic_tss delta_aicc spearman
1           44 bio01 x bio19   0.333      46.44    0.533
2           11 bio10 x bio17   0.554      31.02    0.723
3           32 bio04 x bio14   0.639     240.91    0.357
4            2 bio10 x bio18   0.722       3.14    0.377
5            5 bio05 x bio17   0.734       8.23    0.750
```

![AIC against cross-validated TSS for the 72 candidates of each species](../figures/tss_vs_aic.png)

Three things to read off it.

**The two criteria never pick the same model.** In five species out of five the
AIC winner is not the TSS winner, and the model that discriminates best sits at
AIC rank 44, 11, 32, 2 and 5 of 72.

**A `delta AICc < 2` filter would discard the best-discriminating candidate in
all five** (its `delta AICc` is 46, 31, 241, 3 and 8). The cost is 0.08, 0.10,
0.15, 0.07 and 0.01 units of cross-validated TSS — small for *P. rigida*, a
seventh of the total for *P. strobiformis*.

**They are not orthogonal, though.** Spearman between `tss_cv` and `-AIC` is
0.36 to 0.75: models that fit the presence cells well do tend to discriminate
better. This is worth stating plainly, because it is weaker than the claim in
Velasco & Gonzalez-Salazar (2019) that AIC-based complexity is uncorrelated
with prediction accuracy. In a grid where only the variable pair changes, AIC
carries real information about discrimination. It simply optimises something
else, and the difference shows up exactly where it matters — at the argmax.

## 4.3 Why the two disagree, mechanically

The likelihood rewards a fitted density that puts as much mass as possible on
the cells where the presences are. That is achieved both by a model that
captures the species' response and by a model that is *sharp*: a narrow,
high-contrast surface concentrated on the sampled region scores well even if it
assigns near-zero suitability to unsampled parts of the species' range.

TSS on held-out spatial blocks rewards a different thing: a threshold exists
above which most presences of an unseen block fall and most pseudo-absences of
that block do not. A sharp surface fitted around the sampled points fails this
whenever the held-out block is elsewhere.

For work that projects the model — to other regions, or as here to 60
palaeoclimatic slices over 120 kyr — the second property is the one that
matters, and the first is a plausible route to a confident wrong map.

## 4.4 Scope

This is five species in two clades on one palaeoclimatic product, with a fixed
feature class and a fixed penalty. It is enough to show that the AICc leg of the
protocol changes the selected model, and how much discrimination that costs
here; it is not a general estimate of the effect size across taxa, sample sizes
or feature classes. A wider test would sweep the regularization multiplier as
kuenm does, which by section 3.2 should make the disagreement larger, not
smaller.
