# mstate2 (development version, branch `extensiones`)

Extensions beyond the methods paper, rebuilt on the current version of the
package:

* `LMAJ2()` accepts several landmark times (`t` a vector), estimated
  separately from the same bootstrap resamples or, with `pool = TRUE`,
  stacked on the time since the landmark (van Houwelingen, 2007), which
  halved the width of the intervals in simulation; and baseline covariates
  (`formula`, `newdata`), through multinomial logit models with a free
  baseline for every step fitted in the landmark subsample (the landmark
  approach with covariates of Hoff et al., 2019, in discrete time). `prob`
  and `diff` gain the columns `landmark` (and `profile`), and `boot` is now a
  matrix with one row per row of `prob`.
* `LMAJ2()` landmark supermodel: `formula` can use the special variables
  `landmark` (the landmark time; with `pool = TRUE`) and `step` (the step since
  the landmark), so that pooled estimates can drift with the landmark time and
  covariate effects can change with the time since the landmark (van
  Houwelingen, 2007). Columns that are not estimable in a group (constant,
  functions of the step only, or collinear) are found by a pivoted QR of the
  weighted design and reported in `notes` as `"not estimable"` (was
  `"constant"`).
* `plot.msm2pred()`: `legend` also accepts a position (e.g. `"bottomright"`).
* CRAN preparation: examples for `plot.LMAJ2()`, `plot.probtrans2()` and
  `predict.P2reg_all()`; `\value` for `plot.msm2pred()`; DOIs of the methods
  papers in `Description`; spelling word list. The accented author names in
  the package help page are no longer garbled.
* `as_msdata()`: converts the daily panel of a `prep2()` object into an
  `mstate::msdata` data frame (the state of day t occupies [t, t + 1)), so
  that `mstate::coxph`/`msfit()`/`probtrans()`/`LMAJ()` can be run on the
  same data. With `ties = "breslow"` in `coxph()`, mstate's Aalen-Johansen
  and landmark Aalen-Johansen estimates coincide exactly with `LMAJ2()`.
  Note: on daily data the default Efron ties of `coxph()` (hard-coded in
  `mstate::LMAJ()`) bias these estimates; use Breslow ties.
* `P2reg()` and `P2reg_all()` gain `model = "multinomial"`: a single
  baseline-category logit per history (staying as reference), so the
  predicted probabilities always sum to one; `exp(coef)` is a relative risk
  ratio. Fitted by Newton-Raphson (agrees with `nnet::multinom()`), with
  cluster-robust standard errors by subject.
* `compare_order()`: with a `P1est()` built from a `P2boot` fit, the
  first-order baseline now has percentile bootstrap intervals too, and the
  paired difference of each history from the baseline, with its bootstrap
  interval, is returned (attribute `diff`).
* Documentation: the evolution intervals of `ckequations()`, `compare2()` and
  `overlap_step()` are very conservative beyond the first step (100% coverage
  and up to five times the width of bootstrap intervals in simulation); use a
  `P2boot` fit for inference.
* `prep2()` gains `covariates` (baseline covariates carried into `triples`;
  by default those of an `msprep2()` result), and stores in `triples` the time
  already spent in the current state (`d`) and, in `pairs`, every one-step
  move, including each subject's first move.
* `markov_test()`: tests of the first-order Markov assumption, transition by
  transition or state by state, with a Wald (Cochran's Q) or a
  likelihood-ratio (Anderson and Goodman) statistic and Holm-adjusted
  p-values.
* `P1est()`: the first-order RPE from the same counts, pooling over the
  previous state, with a subject bootstrap. `P2boot()` also keeps the
  first-order matrices of its resamples (`boot1`), which `P1est()` reuses.
* `probtrans2()` and its `plot()` method: n-step predictions with the
  structure of an `mstate::probtrans()` object.
* `compare_order()`, `divergence()` and `divergence_table()`: for how long the
  second-order predictions diverge from a first-order baseline (`P1est()` or
  an `mstate::probtrans()` object). `as_tmat()` gives the transition matrix of
  the observed moves in `mstate::transMat()` format.
* `compare2()` on a `P2boot` fit keeps the replicate curves, and
  `overlap_step()` then also tests the paired difference between the two
  curves (`diff_steps`).
* `markov_test()` gains `method = "logrank"`, now the default: a log-rank
  (Cochran-Mantel-Haenszel) statistic stratified by time, the discrete-time
  counterpart of the tests of Titman and Putter (2022), valid when the
  transition probabilities change with time. It reports a single test when
  only two destinations are possible from a state. It accepts the `prep2()` object
  directly. The Wald version is kept for comparison only (anti-conservative
  in simulations).
* `LMAJ2()` and its `plot()` method: landmark Aalen-Johansen estimates
  (Putter and Spitoni, 2018) of the state occupation probabilities by history,
  the first-order landmark and Markov Aalen-Johansen estimates, and the
  difference between each history and the first-order estimate with paired
  bootstrap intervals.
* `prep2()` stores every one-step move per subject (`moves`), first moves
  included. `P2est()` keeps the time-resolved counts (`N`).
* `P2reg_all()`: `min.events` now applies to each destination; destinations
  with fewer moves keep their RPE probability instead of being fitted on a
  handful of events (which could give separation and infinite estimates).
* `P2reg()` and `P2reg_all()`: discrete-time cause-specific hazard regression
  (complementary log-log link) for each history, with baseline covariates and
  the time scales `s` (non-homogeneous) and `d` (semi-Markov), cluster-robust
  standard errors, and covariate-adjusted n-step predictions through
  `predict()` and `ckequations()`.

# mstate2 0.1.0

First release. Implements the methods of Najera-Zuloaga, Besalú and Gómez
Melis (2025) and reproduces their analysis of the DIVINE cohort
(`vignette("paper")`).

* `msprep2()` and `rnd()`: build the daily panel from the days spent in each
  state (as in DIVINE), from wide data with one `Surv(time, status)` per state
  (as for `mstate::msprep()`) or from an `msdata` object, rounding half days
  up and reporting every record dropped or changed.
* `prep2()`: second-order counting processes $\tilde N_{hj\ell}(s)$ and
  $\tilde Y_{hj}(s-1)$.
* `P2est()`: relative probability estimator (RPE) of the 1-step second-order
  transition probabilities, with variances and confidence intervals
  (Table 2 of the paper).
* `P2boot()`: subject-level bootstrap of the estimates, which gives
  percentile intervals for the n-step predictions of `ckequations()` and
  `compare2()` (an addition to the methods of the paper).
* `ckequations()`: n-step prediction with the extended Chapman-Kolmogorov
  relation and evolution intervals.
* `compare2()` and `overlap_step()`: comparison of the n-step curves across
  the states at the previous time and first overlap of their intervals
  (Section 6.3 and Figures 4-5), with `print()`, `summary()` and `plot()`
  methods.
* `simulate2()`: simulation from a second-order model, with staggered entry
  (Section 5).
