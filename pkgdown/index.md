# mstate2 <img src="man/figures/logo.png" align="right" height="139" alt="mstate2 logo"/>

**Second-order Markov multistate models in R**, illustrated on the DIVINE
cohort. Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("jcarmezim/mstate2", build_vignettes = TRUE)
```





This guide shows how to analyse a multistate process with **second-order
Markov models** in `mstate2`, using the DIVINE cohort of patients hospitalised
with COVID-19, the real-data illustration of Najera-Zuloaga, Besalú and Gómez
Melis (2025). It reproduces the analysis of the paper step by step and adds
bootstrap intervals for the predictions. Each function is introduced where
the analysis needs it, with its arguments, what it computes and how to read
its output. A complete function reference is in `vignette("reference")`.

# 1. Second-order models

A classical multistate model (e.g. with `mstate`) assumes the **first-order
Markov property**: the state at the next time depends on the past only through
the state at the current time. `mstate2` adds one step of memory: the state at
the next time depends on the state at the current time **and at the previous
time**. In discrete time, the basic quantity is the **1-step second-order
transition probability**

$$
P_{hj\ell} = P(X_s = \ell \mid X_{s-1} = j,\; X_{s-2} = h),
$$

where $h$ is the state at the previous time, $j$ the state at the current time
and $\ell$ the state at the next time. States at earlier times are assumed
irrelevant. The pair $(h, j)$ is called the **history**.

Assumptions:

1. **Discrete time**: the process is observed on a regular grid (here, days).
2. **Second order**: the next state depends on $(X_{s-2}, X_{s-1})$ only.
3. **Time homogeneity**: $P_{hj\ell}$ does not depend on $s$.
4. **Independent patients**.

## Notation

| Symbol | Meaning | In the package |
|---|---|---|
| $X_s$ | state occupied at time $s$ | `state` column of a panel |
| $\tilde N_{hj\ell}(s)$ | patients with $X_{s-2} = h$, $X_{s-1} = j$, $X_s = \ell$ | table `N` of `prep2()` |
| $\tilde Y_{hj}(s-1)$ | patients at risk: $X_{s-2} = h$, $X_{s-1} = j$ | table `Y` of `prep2()` |
| $P_{hj\ell}$ | 1-step second-order transition probability | `P2est()$P[j, l, h]` |
| $P_{hj\ell}(1, n)$ | $P(X_{n+1} = \ell \mid X_1 = j, X_0 = h)$, the $n$-step probability | `ckequations()` |

**Tensor layout.** Probabilities are stored in an $M \times M \times M$ array
indexed **`P[j, l, h]`**: rows = state at the current time, columns = state at
the next time, slices = state at the previous time. Each slice `P[, , h]` is an
ordinary transition matrix.

## Package map

| Stage | Function | Output (class) |
|---|---|---|
| Data | `msprep2()`, `rnd()` | daily panel, a tibble `(id, time, state)` (`msm2prep` with its report) |
| Counting processes | `prep2()` | `msm2data` |
| Estimation | `P2est()`, `P2boot()` | `P2est`, `P2boot` |
| Prediction | `ckequations()` | vector / matrix / tibble |
| Does the previous time matter? | `compare2()`, `overlap_step()`, `markov_test()`, `LMAJ2()` | `msm2pred`, list, `markov_test`, `LMAJ2` |
| Covariates | `P2reg()`, `P2reg_all()` | `P2reg`, `P2reg_all` |
| First versus second order | `P1est()`, `probtrans2()`, `compare_order()`, `divergence()`, `divergence_table()`, `as_tmat()`, `as_msdata()` | `P1est`, `probtrans2`, `msm2pred`, data frame, `msdata` |

# 2. The DIVINE cohort

DIVINE followed 2076 patients hospitalised with COVID-19. The multistate
extract is distributed by the DIVINE project
([`msm_data/MSM_Data.RData`](https://github.com/bruigtp/DIVINE/tree/main/msm_data))
and is not included in `mstate2`. It is a data frame `MSM` with one row per
patient:

| Column | Content |
|---|---|
| `id` | patient identifier |
| `inistat` | state at admission (1 = non-severe pneumonia, 2 = severe pneumonia) |
| `t.nosp`, `t.sp`, `t.nimv`, `t.mv`, `t.recov` | days spent in each state |
| `disch.s`, `death.s` | 0/1 indicators of discharge and death |

The states are non-severe pneumonia (`NSP`), severe pneumonia (`SP`),
non-invasive and invasive mechanical ventilation (`NIMV`, `IMV`), recovery after
respiratory support (`Recov`), discharge (`Disch`) and death (`Death`).


```r
library(mstate2)
library(dplyr)
load("MSM_Data.RData")
```




```r
dim(MSM)
#> [1] 2076    9
count(MSM, inistat)                                   # state at admission
#>   inistat    n
#> 1       1 1855
#> 2       2  221
summarise(MSM, discharged = sum(disch.s), died = sum(death.s))
#>   discharged died
#> 1       1858  218
```

# 3. Preparing the data

All the functions of the package work on a **daily panel**: one row per
patient and day, with columns `id`, `time` and `state`. Any data in that form
can be passed to `prep2()`. `msprep2()` builds it from the data and reports
every record it has to change.

## `msprep2()`: from the data to the daily panel

```r
msprep2(data, states = NULL, trans = NULL, durations = NULL, outcome = NULL,
        id = "id", keep = NULL, unit = 1)
```

`msprep2()` plays the role of `mstate::msprep()` for second-order models. The
data can be given in three ways:

| Data | One row per | Arguments |
|---|---|---|
| sojourn (as DIVINE) | patient, with the days spent in each state and how follow-up ended | `durations`, `outcome` |
| wide (as `mstate::msprep()`) | patient, with the time and status of each state | `states = list(initial = NULL, state = Surv(time, status), ...)`, `trans` |
| `msdata` | an object made by `mstate::msprep()` | — |

| Argument | Meaning |
|---|---|
| `states` | wide data: the states in order, each one `Surv(time, status)` or `NULL` (the initial state); sojourn data: optionally, the order of the states |
| `trans` | allowed transitions as text, `c("A -> B -> C", "A -> C")`, or a `mstate::transMat()` matrix; the states with no exit are absorbing |
| `durations`, `outcome` | sojourn data: the column with the days spent in each transient state (in visiting order) and the 0/1 indicator of each absorbing state |
| `id` | patient id column (if missing, the rows are numbered) |
| `keep` | covariates carried into the panel (default: every column that is not used) |
| `unit` | length of a time unit in the units of the data (e.g. `30.4375` from days to months) |

DIVINE gives, for every patient, the days spent in each state
(`durations`, in visiting order) and how follow-up ended (`outcome`, 0/1
indicators of the absorbing states); `states` gives the order of the states
in the tables:


```r
segs  <- c(NSP = "t.nosp", SP = "t.sp", NIMV = "t.nimv", IMV = "t.mv", Recov = "t.recov")
absb  <- c(Disch = "disch.s", Death = "death.s")
x <- msprep2(MSM, durations = segs, outcome = absb,
             states = c("NSP", "SP", "Recov", "NIMV", "IMV", "Disch", "Death"))
x
#> <msm2prep>  discrete-time panel ready for prep2()
#>   layout          : sojourn
#>   subjects        : 2076 (2076 absorbed, 0 censored)
#>   panel rows      : 27736 (time 0 - 138)
#>   states (7)      : NSP, SP, Recov, NIMV, IMV, Disch, Death
#>   absorbing       : Disch, Death
#>   transitions     : 14 types, 3433 in total
#>   issues          : none
panel <- x$panel
count(panel, state)
#> # A tibble: 7 × 2
#>   state     n
#>   <fct> <int>
#> 1 NSP   12432
#> 2 SP     3300
#> 3 Recov  4228
#> 4 NIMV   1019
#> 5 IMV    4681
#> 6 Disch  1858
#> 7 Death   218
```

For each patient, every duration is rounded to whole days, each state is
repeated as many days as its duration, in the order of `durations`, and the
absorbing state whose indicator is 1 is appended. A patient with no event is
right-censored. Because only total durations are available, the order of the
visits is the one given by `durations` and each state is visited at most once.
`count()` gives the patient-days in each state. The column that is not used,
`inistat`, is kept as a covariate.

## `rnd()`: rounding half away from zero


```r
rnd(c(0.5, 1.5, 2.5))
#> [1] 1 2 3
round(c(0.5, 1.5, 2.5))
#> [1] 0 2 2
```

`round()` sends halves to the nearest even integer, so a stay of half a day
would vanish. `rnd()` sends them away from zero, as in the DIVINE analysis.
In DIVINE, 146 severe-pneumonia
stays last a whole number of days plus one half. If a positive stay rounds
to 0 days, `msprep2()` drops it and reports it (`rounded_to_zero`), because
the transitions into and out of that state would be lost; this never happens
in DIVINE.

## Wide data: from `mstate` in one call

The usual `mstate` preparation of the `ebmt3` data needs a transition matrix
built with `transMat()` from state numbers, the time and status columns in two
parallel vectors with `NA` for the initial state, and the covariates listed in
`keep`:

```r
library(mstate)
data(ebmt3)
tmat  <- transMat(x = list(c(2, 3), c(3), c()), names = c("Tx", "PR", "RelDeath"))
covs  <- c("dissub", "age", "drmatch", "tcd", "prtime")
msbmt <- msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
                data = ebmt3, trans = tmat, keep = covs)
```

With `msprep2()` each state carries its own `Surv(time, status)` (column
names without quotes; **survival** does not need to be attached), the state
given as `NULL` is the initial state, the transitions are written as they are
read, and the other columns are kept as covariates:

```r
bmt <- msprep2(ebmt3,
               states = list(Tx       = NULL,
                             PR       = Surv(prtime, prstat),
                             RelDeath = Surv(rfstime, rfsstat)),
               trans  = c("Tx -> PR -> RelDeath", "Tx -> RelDeath"))
```

`trans` is optional: without it, the absorbing states are the states nobody
leaves. The `msdata` object made by `msprep()` is also accepted, with its
covariates: `msprep2(msbmt)`.

`Surv()` checks the time and the status as `survival::Surv()` does: the time
must be numeric and the status 0/1, `TRUE`/`FALSE` or 1/2 (1 = censored,
2 = event, with a warning). A status written as text is not guessed: say
which value is the event, e.g. `Surv(dead_time, dead_status == "yes")`.

## The same patients in the three layouts

Four invented patients of an illness-death model (`healthy` → `ill` →
`dead`, and `healthy` → `dead`):

* patient 1 is healthy until day 3, ill from day 3 and dies on day 7;
* patient 2 is healthy until day 5 and dies on day 5;
* patient 3 is ill from day 2 and still alive at the end (day 9, censored);
* patient 4 stays healthy until the end of follow-up (day 6, censored).


```r
# Sojourn: days spent in each state and how follow-up ended
sojourn <- data.frame(id = 1:4, t_healthy = c(3, 5, 2, 7), t_ill = c(4, 0, 8, 0),
                      dead = c(1, 1, 0, 0))
p1 <- msprep2(sojourn, durations = c(healthy = "t_healthy", ill = "t_ill"),
              outcome = c(dead = "dead"))

# Wide: time of entry (or of censoring, when the status is 0) of each state
wide <- data.frame(id = 1:4, ill_time = c(3, 5, 2, 6), ill_status = c(1, 0, 1, 0),
                   dead_time = c(7, 5, 9, 6), dead_status = c(1, 1, 0, 0),
                   age = c(60, 72, 55, 49))
p2 <- msprep2(wide,
              states = list(healthy = NULL,
                            ill     = Surv(ill_time, ill_status),
                            dead    = Surv(dead_time, dead_status)),
              trans  = c("healthy -> ill -> dead", "healthy -> dead"))

# msdata: the wide data prepared with mstate::msprep()
tmat <- mstate::transMat(x = list(c(2, 3), 3, c()), names = c("healthy", "ill", "dead"))
ms <- mstate::msprep(time = c(NA, "ill_time", "dead_time"),
                     status = c(NA, "ill_status", "dead_status"), data = wide, trans = tmat)
p3 <- msprep2(ms)

p2
#> <msm2prep>  discrete-time panel ready for prep2()
#>   layout          : wide
#>   subjects        : 4 (2 absorbed, 2 censored)
#>   panel rows      : 31 (time 0 - 9)
#>   states (3)      : healthy, ill, dead
#>   absorbing       : dead
#>   transitions     : 3 types, 4 in total (0 not allowed by `trans`)
#>   issues          : none
p2$panel |> filter(id == 1)
#> # A tibble: 8 × 4
#>      id  time state     age
#>   <int> <int> <fct>   <dbl>
#> 1     1     0 healthy    60
#> 2     1     1 healthy    60
#> 3     1     2 healthy    60
#> 4     1     3 ill        60
#> 5     1     4 ill        60
#> 6     1     5 ill        60
#> 7     1     6 ill        60
#> 8     1     7 dead       60
p2$subjects
#> # A tibble: 4 × 7
#>      id first  last entry   exit     rows status  
#>   <int> <int> <int> <chr>   <chr>   <int> <chr>   
#> 1     1     0     7 healthy dead        8 absorbed
#> 2     2     0     5 healthy dead        6 absorbed
#> 3     3     0     9 healthy ill        10 censored
#> 4     4     0     6 healthy healthy     7 censored

# The three panels are identical
identical(p1$panel$state, p2$panel$state)
#> [1] TRUE
identical(p1$panel$state, p3$panel$state)
#> [1] TRUE
```

## What `msprep2()` reports

`msprep2()` never changes the data silently. Every record it drops or
changes is listed in `issues`, with the patient, the state, the time and the
reason, and a single warning gives the counts by type:

| Issue | Meaning |
|---|---|
| `missing` | a state with status 1 but no time, or a time without a valid status (wide) |
| `rounded_to_zero` | a positive stay that rounds to 0 units (sojourn) |
| `same_unit` | two different states in the same time unit: the last one (or an absorbing one) is kept |
| `after_absorbing` | a state entered after the absorbing state |
| `before_start` | a negative time |
| `not_allowed` | a transition not allowed by `trans` (kept) |
| `no_data` | a patient with no usable record |

The same four patients, with typical problems:


```r
# Sojourn: patient 2 spent 0.4 days ill, which rounds to 0 days
bad <- sojourn
bad$t_ill[2] <- 0.4
msprep2(bad, durations = c(healthy = "t_healthy", ill = "t_ill"),
        outcome = c(dead = "dead"))$issues
#> Warning: 1 record(s) were dropped or changed while building the panel (rounded_to_zero:
#> 1); see the `issues` table of the result.
#> # A tibble: 1 × 5
#>      id issue           state time  detail                        
#>   <int> <chr>           <chr> <chr> <chr>                         
#> 1     2 rounded_to_zero ill   <NA>  duration 0.4 rounds to 0 units
```


```r
# Wide: patient 1 became ill but the time is missing; patient 2 has status 9
bad <- wide
bad$ill_time[1] <- NA
bad$dead_status[2] <- 9
msprep2(bad, states = list(healthy = NULL, ill = Surv(ill_time, ill_status),
                           dead = Surv(dead_time, dead_status)))$issues
#> Warning in survival::Surv(time, event): Invalid status value, converted to NA
#> Warning: 2 record(s) were dropped or changed while building the panel (missing: 2); see
#> the `issues` table of the result.
#> # A tibble: 2 × 5
#>      id issue   state time  detail                                                
#>   <int> <chr>   <chr> <chr> <chr>                                                 
#> 1     1 missing ill   <NA>  visited (status 1) but without a time                 
#> 2     2 missing dead  5     time recorded but status missing: not taken as a visit

# In weeks: patients 1 and 3 become ill in the week of admission
msprep2(wide, states = list(healthy = NULL, ill = Surv(ill_time, ill_status),
                            dead = Surv(dead_time, dead_status)),
        unit = 7)$issues
#> Warning: 2 record(s) were dropped or changed while building the panel (same_unit: 2); see
#> the `issues` table of the result.
#> # A tibble: 2 × 5
#>      id issue     state   time  detail                        
#>   <int> <chr>     <chr>   <chr> <chr>                         
#> 1     1 same_unit healthy 0     same time unit as ill (unit 0)
#> 2     3 same_unit healthy 0     same time unit as ill (unit 0)

# A transition that is not allowed: healthy -> dead (patient 2)
y <- msprep2(wide, states = list(healthy = NULL, ill = Surv(ill_time, ill_status),
                                 dead = Surv(dead_time, dead_status)),
             trans = "healthy -> ill -> dead")
#> Warning: 1 record(s) were dropped or changed while building the panel (not_allowed: 1);
#> see the `issues` table of the result.
y$issues
#> # A tibble: 1 × 5
#>      id issue       state time  detail                   
#>   <int> <chr>       <chr> <chr> <chr>                    
#> 1     2 not_allowed dead  <NA>  healthy -> dead at unit 5
summary(y)
#> <msm2prep summary>
#> 
#> Observed transitions (from rows to columns):
#>          to
#> from      healthy ill dead
#>   healthy       0   2    1
#>   ill           0   0    1
#>   dead          0   0    0
#> 
#> Time units observed per subject (rows of the panel), by status:
#> # A tibble: 2 × 5
#>   status   subjects   min median   max
#>   <chr>       <int> <dbl>  <dbl> <dbl>
#> 1 absorbed        2     6    7       8
#> 2 censored        2     7    8.5    10
#> 
#> Records dropped or changed:
#> # A tibble: 1 × 2
#>   issue           n
#>   <chr>       <int>
#> 1 not_allowed     1
```

The result goes straight into `prep2()`, which takes the states and absorbing
states from it.

## `prep2()`: the second-order counting processes

```r
prep2(data, id = "id", time = "time", state = "state",
      states = NULL, absorbing = NULL, drop.na = FALSE, check.consecutive = TRUE)
```

| Argument | Meaning |
|---|---|
| `data` | daily panel |
| `id`, `time`, `state` | column names |
| `states` | state space **and its order** (default: observed states) |
| `absorbing` | absorbing states (default: states that are never left) |
| `drop.na` | drop rows with missing values (with a warning) instead of failing |
| `check.consecutive` | warn if a patient's days are not consecutive |

`prep2()` forms, for every patient, all triples of consecutive days
$(X_{s-2}, X_{s-1}, X_s) = (h, j, \ell)$, and counts them: $\tilde N_{hj\ell}(s)$
is the number of patients with history $(h, j)$ that are in $\ell$ at time $s$,
and $\tilde Y_{hj}(s-1) = \sum_\ell \tilde N_{hj\ell}(s)$ the number at risk.
The first two days of each patient have no complete history and form no triple.


```r
estados <- c("NSP", "SP", "Recov", "NIMV", "IMV", "Disch", "Death")
d <- prep2(panel, states = estados)
d
#> <msm2data>  second-order counting processes
#>   subjects        : 2076
#>   observed triples: 23584
#>   time range      : 0 - 138
#>   states (7)      : NSP, SP, Recov, NIMV, IMV, Disch, Death
#>   absorbing       : Disch, Death
#>   distinct (h,j)  : 12
#>   covariates      : none
head(d$N)
#> # A tibble: 6 × 5
#>   h     j     l         s     N
#>   <fct> <fct> <fct> <int> <int>
#> 1 NSP   NSP   NSP       2  1505
#> 2 NSP   NSP   NSP       3  1306
#> 3 NSP   NSP   NSP       4  1147
#> 4 NSP   NSP   NSP       5   955
#> 5 NSP   NSP   NSP       6   788
#> 6 NSP   NSP   NSP       7   610
head(d$Y)
#> # A tibble: 6 × 4
#>   h     j         s     Y
#>   <fct> <fct> <int> <int>
#> 1 NSP   NSP       2  1658
#> 2 NSP   NSP       3  1505
#> 3 NSP   NSP       4  1306
#> 4 NSP   NSP       5  1147
#> 5 NSP   NSP       6   955
#> 6 NSP   NSP       7   788
```

Besides `N` and `Y`, the object contains `triples`, one row per patient and
day at risk (`id, h, j, l, s`), which `P2boot()` uses to resample patients.

**Why.** The likelihood of a second-order Markov chain depends on the data
only through these counts (Anderson and Goodman, 1957): they are computed
once and every other function reuses them.

`summary()` reports the exposure of each history $(h, j)$: the number of
patient-days at risk (the denominator of the estimator) and the range of
times:


```r
expo <- summary(d)
#> <msm2data summary>
#>   2076 subjects, 23584 triples, time 0-138
#>   exposure per (h, j) pair:
#> # A tibble: 12 × 5
#>    h     j     total_at_risk s_min s_max
#>    <fct> <fct>         <int> <int> <int>
#>  1 NSP   NSP           10577     2    43
#>  2 NSP   SP              411     2    37
#>  3 SP    SP             2668     2    50
#>  4 SP    Recov           223     3    51
#>  5 SP    NIMV            214     2    37
#>  6 SP    IMV             166     2    38
#>  7 Recov Recov          3764     4   138
#>  8 NIMV  Recov           101     3    36
#>  9 NIMV  NIMV            805     3    41
#> 10 NIMV  IMV             102     3    21
#> 11 IMV   Recov           140     4    97
#> 12 IMV   IMV            4413     3    96
```

Histories such as $(\mathrm{NSP}, \mathrm{NSP})$ accumulate more than 10000
patient-days, while $(\mathrm{NIMV}, \mathrm{Recov})$ has
101: the second will have much
wider confidence intervals.

# 4. Estimation

## `P2est()`: the relative probability estimator

```r
P2est(object, conf.level = 0.95, ci = c("wald", "logit"), clip = TRUE)
```

| Argument | Meaning |
|---|---|
| `object` | an `msm2data` object |
| `conf.level` | confidence level |
| `ci` | `"wald"` (symmetric) or `"logit"` (delta method on the log-odds scale) |
| `clip` | truncate Wald intervals to $[0, 1]$ |

Each probability is estimated with the **relative probability estimator**
(RPE), which pools all transitions and all patient-days at risk of the
history:

$$
\tilde P_{hj\ell} = \frac{\sum_s \tilde N_{hj\ell}(s)}{\sum_s \tilde Y_{hj}(s-1)},
\qquad
\mathrm{se} = \sqrt{\frac{\tilde P_{hj\ell}(1-\tilde P_{hj\ell})}{\sum_s \tilde Y_{hj}(s-1)}}.
$$

The standard error comes from the asymptotic variance of the estimator, and
the Wald interval is $\tilde P_{hj\ell} \pm z\,\mathrm{se}$. On DIVINE, the
estimates coincide with those of the paper's code.

For every absorbing state $a$, `P[a, a, h]` is set to 1 for every $h$, so that
no probability is lost when predictions are propagated.


```r
fit <- P2est(d)
fit
#> <P2est>  RPE estimates of 1-step second-order transition probabilities
#>   states: NSP, SP, Recov, NIMV, IMV, Disch, Death
#>   95% wald confidence intervals; 2076 subjects
#>   39 estimated transition probabilities (h -> j -> l)
```

The `estimate` table has one row per observed $(h, j, \ell)$, with the
estimate, standard error, interval, number of transitions (`n.trans`) and
patient-days at risk (`at.risk`). For patients in severe pneumonia at the
current time:


```r
fit$estimate |>
  filter(j == "SP")
#> # A tibble: 10 × 9
#>    h     j     l           p      se   lower   upper n.trans at.risk
#>    <fct> <fct> <fct>   <dbl>   <dbl>   <dbl>   <dbl>   <int>   <int>
#>  1 NSP   SP    SP    0.616   0.0240  0.569   0.663       253     411
#>  2 NSP   SP    Recov 0.00730 0.00420 0       0.0155        3     411
#>  3 NSP   SP    NIMV  0.224   0.0206  0.184   0.264        92     411
#>  4 NSP   SP    IMV   0.151   0.0177  0.116   0.185        62     411
#>  5 NSP   SP    Death 0.00243 0.00243 0       0.00720       1     411
#>  6 SP    SP    SP    0.865   0.00662 0.852   0.878      2307    2668
#>  7 SP    SP    Recov 0.0825  0.00533 0.0720  0.0929      220    2668
#>  8 SP    SP    NIMV  0.0255  0.00305 0.0195  0.0315       68    2668
#>  9 SP    SP    IMV   0.0184  0.00260 0.0133  0.0235       49    2668
#> 10 SP    SP    Death 0.00900 0.00183 0.00541 0.0126       24    2668
```

A patient in `SP` who was in `NSP` at the previous time (who has just
worsened) has a probability of
0.224 of non-invasive ventilation the next
day; one who was already in `SP` at the previous time, of
0.025. A first-order model would give them the
same probability.

The tensor holds the same estimates; `P["SP", , ]` shows, for each state at the
previous time (columns), the distribution of the next state (rows):


```r
round(fit$P["SP", , c("NSP", "SP")], 3)
#>         NSP    SP
#> NSP   0.000 0.000
#> SP    0.616 0.865
#> Recov 0.007 0.082
#> NIMV  0.224 0.025
#> IMV   0.151 0.018
#> Disch 0.000 0.000
#> Death 0.002 0.009
```

**Logit intervals** stay inside $(0, 1)$ and are preferable for small
probabilities:


```r
fit_lg <- P2est(d, ci = "logit")
fit_lg$estimate |>
  filter(j == "SP", l == "Death") |>
  select(h, l, p, lower, upper)
#> # A tibble: 2 × 5
#>   h     l           p    lower  upper
#>   <fct> <fct>   <dbl>    <dbl>  <dbl>
#> 1 NSP   Death 0.00243 0.000343 0.0171
#> 2 SP    Death 0.00900 0.00604  0.0134
```

## `P2boot()`: bootstrap of patients

```r
P2boot(object, B = 200, conf.level = 0.95, seed = NULL)
```

A patient contributes many days to the same history, and the $n$-step
predictions of the next section need intervals that account for the uncertainty of
all the estimates at once. `P2boot()` resamples **whole patients** with
replacement and re-estimates every probability in each of the `B` replicates.
The result is a `P2est` object with the replicates attached and an extra
column `se.boot`; every function that takes a `P2est` also takes a `P2boot`
and then uses **percentile bootstrap intervals**. The per-patient counts are
computed once, so replicates are cheap:


```r
system.time(bt <- P2boot(d, B = 500, seed = 1))
#>    user  system elapsed 
#>   0.519   0.221   0.746
bt$estimate |>
  filter(j == "SP") |>
  select(h, l, p, se, se.boot)
#> # A tibble: 10 × 5
#>    h     l           p      se se.boot
#>    <fct> <fct>   <dbl>   <dbl>   <dbl>
#>  1 NSP   SP    0.616   0.0240  0.0244 
#>  2 NSP   Recov 0.00730 0.00420 0.00419
#>  3 NSP   NIMV  0.224   0.0206  0.0198 
#>  4 NSP   IMV   0.151   0.0177  0.0180 
#>  5 NSP   Death 0.00243 0.00243 0.00238
#>  6 SP    SP    0.865   0.00662 0.00736
#>  7 SP    Recov 0.0825  0.00533 0.00430
#>  8 SP    NIMV  0.0255  0.00305 0.00347
#>  9 SP    IMV   0.0184  0.00260 0.00275
#> 10 SP    Death 0.00900 0.00183 0.00199
```

**Why.** Patients are the independent units and their days are not, so
whole patients are resampled, the standard bootstrap for clustered data
(Davison and Hinkley, 1997; Field and Welsh, 2007). The $n$-step predictions
are non-linear functions of all the estimates; propagating every replicate
and taking percentiles (Efron and Tibshirani, 1993) avoids a cumbersome
delta-method variance.

# 5. Prediction

## `ckequations()`: the extended Chapman–Kolmogorov relation

```r
ckequations(x, h, j, l = NULL, nsteps = 9, bounds = FALSE)
```

| Argument | Meaning |
|---|---|
| `x` | a `P2est` or `P2boot` object, or any $M \times M \times M$ tensor |
| `h`, `j` | state at time 0 (the previous time) and at time 1 (the current time) |
| `l` | target state(s); `NULL` = the whole distribution |
| `nsteps` | horizon $n$ |
| `bounds` | add intervals: evolution intervals for a `P2est`, percentile intervals for a `P2boot` |

It computes $P_{hj\ell}(1, n) = P(X_{n+1} = \ell \mid X_1 = j, X_0 = h)$. The
second-order chain is rewritten as a first-order chain on **pairs**
$Z_s = (X_{s-1}, X_s)$, with transition matrix
$Q_{(a,b) \to (b,c)} = P_{abc}$; the distribution of the pair is multiplied by
$Q$ once per step, which is exact and linear in $n$.

Distribution of the state over the next 9 days for a patient in `SP` who was
in `NSP` at the previous time:


```r
round(ckequations(fit, h = "NSP", j = "SP", nsteps = 9), 3)
#>       NSP    SP Recov  NIMV   IMV Disch Death
#>  [1,]   0 0.616 0.007 0.224 0.151 0.000 0.002
#>  [2,]   0 0.532 0.067 0.182 0.204 0.001 0.015
#>  [3,]   0 0.460 0.132 0.159 0.217 0.005 0.028
#>  [4,]   0 0.398 0.183 0.138 0.226 0.015 0.040
#>  [5,]   0 0.344 0.220 0.120 0.231 0.032 0.052
#>  [6,]   0 0.298 0.247 0.105 0.234 0.054 0.063
#>  [7,]   0 0.257 0.264 0.091 0.235 0.079 0.074
#>  [8,]   0 0.222 0.275 0.079 0.234 0.106 0.084
#>  [9,]   0 0.192 0.279 0.069 0.231 0.135 0.094
```

Each row sums to 1. With one target and `bounds = TRUE`, the paper's
**evolution intervals** propagate the lower and upper confidence tensors:


```r
ckequations(fit, h = "NSP", j = "SP", l = "NIMV", nsteps = 9, bounds = TRUE)
#> # A tibble: 9 × 4
#>       n estimate  lower upper
#>   <int>    <dbl>  <dbl> <dbl>
#> 1     1   0.224  0.184  0.264
#> 2     2   0.182  0.137  0.233
#> 3     3   0.159  0.114  0.211
#> 4     4   0.138  0.0958 0.190
#> 5     5   0.120  0.0804 0.172
#> 6     6   0.105  0.0675 0.154
#> 7     7   0.0912 0.0568 0.139
#> 8     8   0.0793 0.0478 0.124
#> 9     9   0.0689 0.0403 0.111
```

These intervals are conservative: they assume that all the probabilities are
simultaneously at their lower (or upper) limit, so they widen quickly with $n$.
In a simulation with 150 patients their coverage was 95% at $n = 1$ but 100%
from $n = 2$ on, and at $n = 8$ they were five times wider than bootstrap
intervals, which kept 94–95% coverage at every step. For inference, use a
`P2boot` object, whose intervals are bootstrap percentiles:


```r
ckequations(bt, h = "NSP", j = "SP", l = "NIMV", nsteps = 9, bounds = TRUE)
#> # A tibble: 9 × 4
#>       n estimate  lower  upper
#>   <int>    <dbl>  <dbl>  <dbl>
#> 1     1   0.224  0.183  0.261 
#> 2     2   0.182  0.150  0.213 
#> 3     3   0.159  0.133  0.185 
#> 4     4   0.138  0.116  0.161 
#> 5     5   0.120  0.0989 0.141 
#> 6     6   0.105  0.0858 0.124 
#> 7     7   0.0912 0.0743 0.109 
#> 8     8   0.0793 0.0626 0.0968
#> 9     9   0.0689 0.0530 0.0850
```

## `probtrans2()`: predictions in `mstate`'s format

```r
probtrans2(x, h = NULL, j = NULL, nsteps = 9)
plot(x, from = NULL, type = c("filled", "stacked", "single", "separate"), ...)
```

`probtrans2()` returns the same predictions with the structure of an
`mstate::probtrans()` object: one data frame per starting state, with columns
`time`, `pstate1`, ..., `pstateM` and `se1`, ..., `seM` (bootstrap standard
deviations for a `P2boot` fit), plus `trans`, `method`, `predt = 1` and
`direction`. Following `mstate`, the list is indexed by the position of the
current state (`SP` is state 2):


```r
pt_nsp <- probtrans2(bt, h = "NSP", j = "SP", nsteps = 20)
pt_sp  <- probtrans2(bt, h = "SP",  j = "SP", nsteps = 20)
round(head(pt_nsp[[2]][, c("time", paste0("pstate", 1:7))], 4), 3)
#>   time pstate1 pstate2 pstate3 pstate4 pstate5 pstate6 pstate7
#> 1    1       0   1.000   0.000   0.000   0.000   0.000   0.000
#> 2    2       0   0.616   0.007   0.224   0.151   0.000   0.002
#> 3    3       0   0.532   0.067   0.182   0.204   0.001   0.015
#> 4    4       0   0.460   0.132   0.159   0.217   0.005   0.028
```

The `plot()` method uses `mstate`'s plot types:


```r
op <- par(mfrow = c(1, 2))
plot(pt_nsp, type = "filled", xlab = "day")
plot(pt_sp,  type = "filled", xlab = "day")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-probtrans2-plot-1.png" alt="plot of chunk probtrans2-plot"  />
<p class="caption">plot of chunk probtrans2-plot</p>
</div>

```r
par(op)
```

A patient in `SP` who was in `NSP` at the previous time (left) goes through
ventilation much more often during the first week than one who was already in
`SP` (right).

# 6. Does the previous time matter?

## `compare2()` and `overlap_step()`: for how long?

```r
compare2(object, h, j, l, nsteps = 9, bounds = TRUE)
overlap_step(x)
```

`compare2()` computes the $n$-step curves $P_{hj\ell}(1, n)$ for several states
at the previous time `h`, with a common current state `j` and target `l`, and
returns an `msm2pred` object with `print()`, `summary()` and `plot()` methods.
`overlap_step()` finds, for two curves, the **first step at which their
intervals overlap**: from then on, the state at the previous time no longer
changes the prediction significantly. It returns the step `n`, the time
`s = n + 1`, the number of leading steps with separated intervals and the
separation $\max(L_1, L_2) - \min(U_1, U_2)$ at each step.

With the **evolution intervals** of the paper:


```r
cmp_nimv <- compare2(fit, h = c("NSP", "SP"), j = "SP", l = "NIMV")
cmp_imv  <- compare2(fit, h = c("NSP", "SP"), j = "SP", l = "IMV")
summary(cmp_nimv)
#> Trajectory comparison (RPE, 95% evolution intervals)
#>   target 'NIMV' via current state 'SP'; preceding: NSP, SP
#>   intervals first overlap at step 5 (time s = 6); significant for the first 4 step(s).
summary(cmp_imv)
#> Trajectory comparison (RPE, 95% evolution intervals)
#>   target 'IMV' via current state 'SP'; preceding: NSP, SP
#>   intervals first overlap at step 7 (time s = 8); significant for the first 6 step(s).
```


```r
op <- par(mfrow = c(1, 2))
plot(cmp_nimv, dualaxis = FALSE, xlab = "steps (n)", main = "SP -> NIMV")
plot(cmp_imv,  dualaxis = FALSE, xlab = "steps (n)", main = "SP -> IMV")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-compare2-plot-1.png" alt="plot of chunk compare2-plot"  />
<p class="caption">plot of chunk compare2-plot</p>
</div>

```r
par(op)
```

The dotted line marks the first overlap: 5 days for `NIMV` and 7 for `IMV`,
as in the paper. With a `P2boot` fit the same comparison uses bootstrap
intervals, which are narrower than the evolution intervals:


```r
cmp_b <- compare2(bt, h = c("NSP", "SP"), j = "SP", l = "NIMV")
summary(cmp_b)
#> Trajectory comparison (RPE, 95% bootstrap intervals)
#>   target 'NIMV' via current state 'SP'; preceding: NSP, SP
#>   intervals first overlap at step 8 (time s = 9); significant for the first 7 step(s).
#>   paired bootstrap test of the difference: significant for the first 9 step(s).
plot(cmp_b, dualaxis = FALSE, xlab = "steps (n)", main = "SP -> NIMV (bootstrap)")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-compare2-boot-1.png" alt="plot of chunk compare2-boot"  />
<p class="caption">plot of chunk compare2-boot</p>
</div>

The bootstrap replicates also allow a direct test of the difference between
the two curves: both come from the same resamples, so the percentile interval
of their paired difference is computed at every step (`diff_steps` in
`overlap_step()`, last line of `summary()`). Non-overlap of two separate
intervals is a more conservative criterion (Schenker and Gentleman, 2001).

## `markov_test()`: a formal test of the first-order assumption

```r
markov_test(object, min.h = 2, method = c("logrank", "lrt", "wald"),
            by = c("transition", "state"), p.adjust = "holm")
```

$H_0$: $P_{hj\ell}$ does not depend on $h$, i.e. the process is first order.
`object` is a `prep2()` or a `P2est()` object.

* `method = "logrank"` (default): at every time $s$, the patients in $j$ form
  a $K \times L$ table (state at the previous time $\times$ destination). The
  observed minus expected counts under $H_0$ are summed over time, with their
  hypergeometric variance, into a Cochran–Mantel–Haenszel statistic
  $U^\top V^{-} U \sim \chi^2$ (Mantel and Haenszel, 1959). Stratifying by
  time, it stays valid when the transition probabilities change with time; it
  is the discrete-time counterpart of the log-rank tests of the Markov
  property of Titman and Putter (2022). It needs histories that are at risk at
  the same times.
* `method = "wald"`: for each transition $j \to \ell$, a Cochran-type
  heterogeneity statistic on the estimates and standard errors of `P2est()`,
  $Q_{j\ell} = \sum_h w_h(\hat P_{hj\ell} - \bar P_{j\ell})^2 \sim \chi^2_{K-1}$,
  with $w_h = 1/\mathrm{se}^2_{hj\ell}$. Histories with $\mathrm{se} = 0$ are
  dropped. It is anti-conservative in small samples and is kept only for
  comparison.
* `method = "lrt"`: the likelihood-ratio test of Anderson and Goodman (1957),
  computed from the counts; it keeps histories with no events. It assumes
  transition probabilities constant in time: when they change with time and
  the mix of histories changes too, it rejects a first-order process.
* `by = "transition"` gives one test per $j \to \ell$ ($K - 1$ degrees of
  freedom; a single test when only two destinations are possible from $j$);
  `by = "state"` one joint test per current state $j$, with all the
  destinations ($(K-1)(L-1)$ degrees of freedom).

The likelihood-ratio and Wald tests rely on the likelihood factorising over histories, which makes the
estimates for different states at the previous time asymptotically
independent. The column `pooled` is the first-order estimate under $H_0$, and
`p.adj` the Holm-adjusted p-value (Holm, 1979), which controls the family-wise
error rate over all the tests of the table.

**Why.** The likelihood-ratio test is the classical test of the order of a
Markov chain observed on many subjects (Anderson and Goodman, 1957;
Billingsley, 1961); the Wald version is Cochran's (1954) heterogeneity
statistic applied to the estimates of the different histories. In simulation
(`desarrollo/` folder of the source repository), with a first-order process
whose probabilities change with time, the log-rank test kept its 5% level
while the likelihood-ratio test rejected far more often; with a homogeneous
process both kept the level and had similar power.


```r
markov_test(d, by = "state")
#> <markov_test>  Log-rank (time-stratified Mantel-Haenszel) test of the first-order Markov assumption
#>   H0 (per current state j): P(X_s = . | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   4 test(s); sorted by ascending p-value
#> 
#>      j K L df statistic p.value  p.adj
#>     SP 2 5  4   171.244  0.0000 0.0000
#>  Recov 4 3  6    79.006  0.0000 0.0000
#>   NIMV 2 4  3    19.079  0.0003 0.0005
#>    IMV 3 3  4     4.275  0.3701 0.3701
markov_test(d)
#> <markov_test>  Log-rank (time-stratified Mantel-Haenszel) test of the first-order Markov assumption
#>   H0 (per transition): P(X_s = l | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   15 test(s); sorted by ascending p-value
#> 
#>      j     l K df statistic p.value pooled  p.adj
#>     SP    SP 2  1   93.2276  0.0000 0.8314 0.0000
#>     SP  NIMV 2  1   83.7516  0.0000 0.0520 0.0000
#>  Recov Recov 4  3   78.4699  0.0000 0.8903 0.0000
#>  Recov Disch 4  3   74.4966  0.0000 0.1069 0.0000
#>     SP   IMV 2  1   62.8331  0.0000 0.0361 0.0000
#>   NIMV Recov 2  1    9.9959  0.0016 0.0991 0.0157
#>   NIMV   IMV 2  1    9.9721  0.0016 0.1001 0.0157
#>     SP Death 2  1    7.1223  0.0076 0.0081 0.0609
#>     SP Recov 2  1    7.0374  0.0080 0.0724 0.0609
#>    IMV Death 3  2    4.0987  0.1288 0.0273 0.7729
#>  Recov Death 4  3    3.5322  0.3166 0.0028 1.0000
#>    IMV   IMV 3  2    2.1124  0.3478 0.9427 1.0000
#>   NIMV Death 2  1    0.5570  0.4555 0.0108 1.0000
#>   NIMV  NIMV 2  1    0.3678  0.5442 0.7900 1.0000
#>    IMV Recov 3  2    0.1783  0.9147 0.0299 1.0000
markov_test(d, method = "lrt")
#> <markov_test>  Likelihood-ratio (time-homogeneous) test of the first-order Markov assumption
#>   H0 (per transition): P(X_s = l | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   15 test(s); sorted by ascending p-value
#> 
#>      j     l K df statistic p.value pooled  p.adj
#>     SP  NIMV 2  1   187.440  0.0000 0.0520 0.0000
#>     SP    SP 2  1   130.707  0.0000 0.8314 0.0000
#>     SP   IMV 2  1   118.112  0.0000 0.0361 0.0000
#>     SP Recov 2  1    45.441  0.0000 0.0724 0.0000
#>  Recov Recov 4  3    46.011  0.0000 0.8903 0.0000
#>  Recov Disch 4  3    44.014  0.0000 0.1069 0.0000
#>   NIMV   IMV 2  1    31.113  0.0000 0.1001 0.0000
#>   NIMV Recov 2  1    19.491  0.0000 0.0991 0.0001
#>   NIMV  NIMV 2  1     3.479  0.0621 0.7900 0.4350
#>     SP Death 2  1     2.523  0.1122 0.0081 0.6732
#>   NIMV Death 2  1     1.382  0.2398 0.0108 1.0000
#>    IMV Death 3  2     2.077  0.3540 0.0273 1.0000
#>    IMV   IMV 3  2     1.820  0.4025 0.9427 1.0000
#>  Recov Death 4  3     2.794  0.4245 0.0028 1.0000
#>    IMV Recov 3  2     1.425  0.4904 0.0299 1.0000
```

By state, the log-rank test rejects the first-order assumption for severe
pneumonia, recovery and non-invasive ventilation, but not for invasive
ventilation: once a patient is in `IMV`, the state at the previous time does
not change the next day's prognosis. The conclusions hold after Holm's
adjustment. The likelihood-ratio test reaches the same conclusions, but the
two tests differ for some transitions. Moving from `SP` to `Recov` is strongly
rejected by the likelihood-ratio test (adjusted $p < 0.0001$), but not by the
log-rank test after adjustment ($p = 0.06$). The likelihood-ratio test assumes
probabilities constant in time, and the mix of histories in `SP` changes with
the day of follow-up. The log-rank test, stratified by day, is not affected by
this change, so it is the one to report.

## `LMAJ2()`: landmark Aalen–Johansen by state at the previous time

```r
LMAJ2(object, j, t, nsteps = 9, h = NULL, baseline = c("LMAJ", "Markov AJ"),
      pool = FALSE, formula = NULL, newdata = NULL, min.events = 5,
      B = 200, conf.level = 0.95, min.n = 5, seed = NULL)
```

The RPE and `ckequations()` assume that the process is second order. The
landmark Aalen–Johansen estimator (Putter and Spitoni, 2018) makes no Markov
assumption: it takes the patients who are in $j$ at the landmark time $t$ and
estimates the probability of being in each state $t + n$ days later from
their own follow-up only. `LMAJ2()` does this separately for each state $h$
at the previous time ($X_{t-1} = h$), for all the patients in $j$ at $t$
(`"LMAJ"`), and with the first-order Aalen–Johansen estimator (`"Markov AJ"`).
Patients are resampled to give percentile intervals and the paired difference
of each history from the baseline. With complete daily follow-up the
estimates are the empirical proportions.

**Why.** If the curves of the different histories differ, the state at the
previous time matters for prediction without relying on any Markov model;
if `"LMAJ"` and `"Markov AJ"` differ, the first-order model is wrong for
these patients.


```r
lm5 <- LMAJ2(d, j = "SP", t = 5, nsteps = 14, B = 200, seed = 1)
lm5
#> <LMAJ2>  landmark Aalen-Johansen estimates from state 'SP' at t = 5 (14 steps)
#>   history: state at the previous time, X_{t-1} = h
#>   t = 5: NSP (32), SP (225), LMAJ (257), Markov AJ (1517)
#>   200 bootstrap replicates, 95% percentile intervals; differences against 'LMAJ'
plot(lm5, state = "NIMV")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-lmaj2-1.png" alt="plot of chunk lmaj2"  />
<p class="caption">plot of chunk lmaj2</p>
</div>

A single landmark uses few patients. `t` accepts several landmarks: with
`pool = TRUE` the landmark data sets are stacked on the time since the
landmark (van Houwelingen, 2007), which estimates the probabilities averaged
over the landmarks and is much more precise when they do not change much with
$t$. In a simulation, pooling five landmarks halved the width of the
intervals and kept their coverage.


```r
lmp <- LMAJ2(d, j = "SP", t = 3:7, nsteps = 14, pool = TRUE, B = 200, seed = 1)
lmp
#> <LMAJ2>  landmark Aalen-Johansen estimates from state 'SP' at t = 3, 4, 5, 6, 7 (14 steps; landmarks pooled)
#>   history: state at the previous time, X_{t-1} = h
#>   pooled: NSP (162), SP (1065), LMAJ (1227), Markov AJ (7520)
#>   200 bootstrap replicates, 95% percentile intervals; differences against 'LMAJ'
plot(lmp, state = "NIMV")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-lmaj2-pool-1.png" alt="plot of chunk lmaj2-pool"  />
<p class="caption">plot of chunk lmaj2-pool</p>
</div>

# 7. Covariates

## `P2reg()`: discrete-time hazard regression

```r
P2reg(object, h, j, l = NULL, formula = ~1, family = binomial("cloglog"),
      cluster = FALSE, ...)
```

| Argument | Meaning |
|---|---|
| `object` | `msm2data` built with `prep2(..., covariates = )` (or from an `msprep2()` result, which passes its covariates) |
| `h`, `j` | the history that defines the risk set |
| `l` | destinations (default: all the moves observed from $(h, j)$) |
| `formula` | one-sided formula with baseline covariates, `s` (time) and `d` (days in the current state) |
| `family` | GLM family; the default complementary log-log link gives hazard ratios |
| `cluster` | robust standard errors clustered by patient (needs `sandwich`) |

For the history $(h, j)$, each row of `triples` is a patient-day at risk. For
each move $\ell \neq j$ (by default; staying is the complement), `P2reg()` fits
a binary GLM with response "moves to $\ell$" versus "stays or moves
elsewhere":

$$
\mathrm{cloglog}\,P(X_s = \ell \mid X_{s-1} = j, X_{s-2} = h, Z) = \gamma_{hj\ell} + \beta^\top_{hj\ell} Z .
$$

The probability modelled is the discrete-time cause-specific hazard of
moving to $\ell$ (Tutz and Schmid, 2016). With the cloglog link, $e^\beta$ is
the ratio of $-\log(1-\lambda)$ between two covariate values: exactly a hazard
ratio when there is one type of event and time is grouped (Prentice and
Gloeckler, 1978), and approximately the cause-specific hazard ratio when the
daily probabilities of moving are small. With `formula = ~1` the fitted
probability is exactly the RPE of `P2est()`.

**Why.** Each indicator "moves to $\ell$" is a Bernoulli variable with
probability $\lambda_{hj\ell}(Z)$, the marginal of the multinomial transition,
so each binomial likelihood is a valid marginal likelihood and gives
consistent estimates (a composite-likelihood argument; Varin, Reid and Firth,
2011). The price is some efficiency and that the fitted probabilities are not
forced to sum to at most one; a multinomial model would impose it. Given the
model, the days of a patient are conditionally independent, so model-based
standard errors are valid; `cluster = TRUE` (standard errors clustered by
patient; Liang and Zeger, 1986) protects against correlation beyond the model,
such as unobserved frailty, and is the recommended choice for reporting.

The panel of `msprep2()` keeps `inistat`, the state at admission; we use it as
a baseline covariate:


```r
panel_cov <- mutate(panel, ingreso_SP = as.integer(inistat == 2))   # admitted in severe pneumonia
dc <- prep2(panel_cov, states = estados, covariates = "ingreso_SP")
```


```r
r1 <- P2reg(dc, h = "SP", j = "SP", formula = ~ ingreso_SP, cluster = TRUE)
summary(r1)
#> <P2reg>  discrete-time cause-specific hazard regression, (h, j) = (SP, SP)
#>   link: cloglog (exp(coef) is a hazard ratio)
#>   95% CIs; cluster-robust (subject id) standard errors
#>      l        term estimate     se     HR HR.lower HR.upper p.value
#>  Death (Intercept)  -4.9620 0.2868 0.0070   0.0040   0.0123  0.0000
#>  Death  ingreso_SP   0.6772 0.4316 1.9684   0.8448   4.5865  0.1166
#>    IMV (Intercept)  -4.1212 0.1957 0.0162   0.0111   0.0238  0.0000
#>    IMV  ingreso_SP   0.3880 0.3179 1.4740   0.7904   2.7486  0.2224
#>   NIMV (Intercept)  -3.7814 0.1688 0.0228   0.0164   0.0317  0.0000
#>   NIMV  ingreso_SP   0.3663 0.2873 1.4424   0.8213   2.5332  0.2023
#>  Recov (Intercept)  -2.3597 0.0618 0.0945   0.0837   0.1066  0.0000
#>  Recov  ingreso_SP  -0.3454 0.1205 0.7079   0.5590   0.8964  0.0041
```

Among patients in `SP` at the previous and the current time, those admitted
directly in severe pneumonia recover less (hazard ratio
0.71). The intercept row gives
$e^\gamma$, the baseline one-day cumulative hazard, not a hazard ratio.

`predict()` gives the 1-step probabilities of each move for covariate
profiles; the probability of staying in `SP` is one minus their sum:


```r
predict(r1, newdata = data.frame(ingreso_SP = c(0, 1)))
#>      Death     IMV    NIMV   Recov
#> 1 0.006974 0.01609 0.02253 0.09013
#> 2 0.013682 0.02363 0.03234 0.06468
```

## Time scales: non-homogeneous and semi-Markov baselines

The formula may use `s`, the time of follow-up (a **non-homogeneous**
baseline), and `d`, the days already spent in the current state (a
**semi-Markov** baseline), for example `~ splines::ns(s, 3)` or `~ log(d)`:


```r
r2 <- P2reg(dc, h = "SP", j = "SP", l = c("Recov", "NIMV", "Death"),
            formula = ~ log(d) + s, cluster = TRUE)
summary(r2)
#> <P2reg>  discrete-time cause-specific hazard regression, (h, j) = (SP, SP)
#>   link: cloglog (exp(coef) is a hazard ratio)
#>   95% CIs; cluster-robust (subject id) standard errors
#>      l        term estimate     se     HR HR.lower HR.upper p.value
#>  Recov (Intercept)  -4.0042 0.2641 0.0182   0.0109   0.0306  0.0000
#>  Recov      log(d)   1.0868 0.2049 2.9647   1.9842   4.4297  0.0000
#>  Recov           s  -0.0546 0.0151 0.9469   0.9192   0.9754  0.0003
#>   NIMV (Intercept)  -1.6131 0.2784 0.1993   0.1155   0.3439  0.0000
#>   NIMV      log(d)  -1.4091 0.4301 0.2444   0.1052   0.5677  0.0011
#>   NIMV           s   0.0134 0.0622 1.0135   0.8972   1.1449  0.8291
#>  Death (Intercept)  -3.1629 0.5573 0.0423   0.0142   0.1261  0.0000
#>  Death      log(d)   0.3488 0.6630 1.4173   0.3865   5.1978  0.5988
#>  Death           s  -0.2929 0.1107 0.7461   0.6005   0.9269  0.0082
```

The longer a patient has been in severe pneumonia, the higher the hazard of
recovery and the lower the hazard of non-invasive ventilation. `plot()` draws
the hazard ratios:


```r
plot(r2)
```

<div class="figure" style="text-align: center">
<img src="figures/guide-p2reg-plot-1.png" alt="plot of chunk p2reg-plot"  />
<p class="caption">plot of chunk p2reg-plot</p>
</div>

## `P2reg_all()`: covariate-adjusted multi-step prediction

```r
P2reg_all(object, formula = ~1, family = binomial("cloglog"), cluster = FALSE,
          min.events = 5, ...)
predict(object, newdata)
```

`P2reg_all()` fits `P2reg()` for every history $(h, j)$ with a transient $j$,
modelling the moves $j \to \ell$ ($\ell \neq j$); histories with fewer than
`min.events` moves keep their RPE. `predict()` assembles, for a covariate
profile, the full tensor `P[j, l, h]` (staying = 1 minus the moves), which
`ckequations()` uses like any estimated tensor. With `formula = ~1` the tensor
is exactly that of `P2est()`.


```r
a <- P2reg_all(dc, formula = ~ ingreso_SP)
a
#> <P2reg_all>  covariate-adjusted second-order model (cloglog link)
#>   covariates  : ingreso_SP
#>   histories   : 9 modelled, 3 kept at the RPE
#>   not estimable (constant in the risk set; set to 0 in predictions): (NSP, NSP) ingreso_SP; (NSP, SP) ingreso_SP
#>   destinations kept at the RPE (< min.events moves): (NSP, SP) -> Death, Recov; (SP, NIMV) -> Death; (NIMV, IMV) -> Recov
```

`ingreso_SP` is constant in the histories $(\mathrm{NSP}, \mathrm{NSP})$ and
$(\mathrm{NSP}, \mathrm{SP})$ (every patient there was admitted in `NSP`), so
its effect cannot be estimated there; the package reports it and uses 0 for
those terms.

Probability of death within 7, 14 and 30 days for a patient in `SP` at the
previous and the current time, by state at admission:


```r
T0 <- predict(a, data.frame(ingreso_SP = 0))
#> Warning: Some terms are not estimable in some histories (the covariate is constant in
#> their risk set) and were set to 0; see print(object).
T1 <- predict(a, data.frame(ingreso_SP = 1))
#> Warning: Some terms are not estimable in some histories (the covariate is constant in
#> their risk set) and were set to 0; see print(object).
rbind(admitted_NSP = ckequations(T0, "SP", "SP", "Death", 30)[c(7, 14, 30)],
      admitted_SP  = ckequations(T1, "SP", "SP", "Death", 30)[c(7, 14, 30)])
#>                 [,1]    [,2]   [,3]
#> admitted_NSP 0.04723 0.08537 0.1325
#> admitted_SP  0.08460 0.14987 0.2406
```

## The multinomial model

With binary models fitted separately for each destination, nothing forces the
predicted moves to add up to less than one (`predict()` rescales them with a
warning when they do). `model = "multinomial"` fits instead one
baseline-category logit per history, with staying in $j$ as the reference:

$$
P_{hj\ell}(Z) = \frac{\exp(\alpha_{hj\ell} + Z^\top\beta_{hj\ell})}
{1 + \sum_{k \neq j}\exp(\alpha_{hjk} + Z^\top\beta_{hjk})}, \qquad \ell \neq j,
$$

so all the probabilities are positive and sum to one. $\exp(\beta)$ is a
relative risk ratio: the change in the odds of moving to $\ell$ rather than
staying. With `formula = ~1` the tensor is again exactly that of `P2est()`.


```r
r3 <- P2reg(dc, h = "SP", j = "SP", formula = ~ ingreso_SP, model = "multinomial", cluster = TRUE)
summary(r3)
#> <P2reg>  multinomial logit regression of the next state, (h, j) = (SP, SP)
#>   multinomial logit, reference = staying in SP (exp(coef) is a relative risk ratio, RRR)
#>   95% CIs; cluster-robust (subject id) standard errors
#>      l        term estimate     se    RRR RRR.lower RRR.upper p.value
#>  Death (Intercept)  -4.8197 0.2896 0.0081    0.0046    0.0142  0.0000
#>  Death  ingreso_SP   0.6722 0.4381 1.9586    0.8299    4.6222  0.1249
#>    IMV (Intercept)  -3.9834 0.1994 0.0186    0.0126    0.0275  0.0000
#>    IMV  ingreso_SP   0.3825 0.3255 1.4659    0.7746    2.7743  0.2399
#>   NIMV (Intercept)  -3.6469 0.1728 0.0261    0.0186    0.0366  0.0000
#>   NIMV  ingreso_SP   0.3597 0.2963 1.4329    0.8016    2.5613  0.2248
#>  Recov (Intercept)  -2.2606 0.0663 0.1043    0.0916    0.1187  0.0000
#>  Recov  ingreso_SP  -0.3335 0.1279 0.7164    0.5576    0.9205  0.0091
am <- P2reg_all(dc, formula = ~ ingreso_SP, model = "multinomial")
rbind(admitted_NSP = ckequations(predict(am, data.frame(ingreso_SP = 0)), "SP", "SP", "Death", 30)[c(7, 14, 30)],
      admitted_SP  = ckequations(predict(am, data.frame(ingreso_SP = 1)), "SP", "SP", "Death", 30)[c(7, 14, 30)])
#> Warning: Some terms are not estimable in some histories (the covariate is constant in
#> their risk set) and were set to 0; see print(object).

#> Warning: Some terms are not estimable in some histories (the covariate is constant in
#> their risk set) and were set to 0; see print(object).
#>                 [,1]    [,2]   [,3]
#> admitted_NSP 0.04723 0.08537 0.1326
#> admitted_SP  0.08459 0.14985 0.2405
```

**Why.** The multinomial logit is the standard model for a categorical
outcome with more than two values (Agresti, 2013), and in discrete time it
models competing transitions jointly (Tutz and Schmid, 2016). The binary
cloglog models are easier to interpret as hazard ratios; the multinomial
model is preferable for prediction.

## Covariates without the Markov assumption: `LMAJ2(formula = )`

`P2reg_all()` adjusts the second-order model for covariates. `LMAJ2()` does
the same without assuming any Markov order: in the landmark subsample of each
history, a multinomial logit with a free baseline for every day after the
landmark and covariate effects is fitted for each state, and the predicted
one-step matrices are multiplied as in the Aalen–Johansen estimator (the
landmark approach with covariates of Hoff et al., 2019, in discrete time).
With `formula = ~1` it is the estimator without covariates.


```r
lmc <- LMAJ2(dc, j = "SP", t = 5, nsteps = 14, B = 200, seed = 1,
             formula = ~ ingreso_SP, newdata = data.frame(ingreso_SP = 0:1))
#> Warning: Some regression models of the landmark data did not converge or have very large
#> coefficients (probably separation: the covariates predict some moves perfectly), so their
#> predictions are unreliable: Markov AJ@5 NIMV->Death. Use fewer covariates or a larger
#> `min.events`.
subset(lmc$prob, state == "Death" & step %in% c(7, 14) & group != "Markov AJ")
#> # A tibble: 12 × 11
#>    group landmark profile n.subjects  step  time state estimate     se        lower  upper
#>    <chr>    <dbl> <chr>        <dbl> <int> <dbl> <chr>    <dbl>  <dbl>        <dbl>  <dbl>
#>  1 NSP          5 1               32     7    12 Death   0.125  0.0626      0       0.264 
#>  2 NSP          5 1               32    14    19 Death   0.125  0.0626      0       0.264 
#>  3 NSP          5 2               32     7    12 Death   0.125  0.0626      0       0.264 
#>  4 NSP          5 2               32    14    19 Death   0.125  0.0626      0       0.264 
#>  5 SP           5 1              225     7    12 Death   0.0482 0.0158      1.78e-2 0.0789
#>  6 SP           5 1              225    14    19 Death   0.0833 0.0224      4.09e-2 0.128 
#>  7 SP           5 2              225     7    12 Death   0.0508 0.0292      5.97e-9 0.112 
#>  8 SP           5 2              225    14    19 Death   0.0886 0.0352      2.42e-2 0.167 
#>  9 LMAJ         5 1              257     7    12 Death   0.0582 0.0153      3.19e-2 0.0917
#> 10 LMAJ         5 1              257    14    19 Death   0.0900 0.0205      5.59e-2 0.134 
#> 11 LMAJ         5 2              257     7    12 Death   0.0601 0.0295      1.00e-2 0.118 
#> 12 LMAJ         5 2              257    14    19 Death   0.0893 0.0346      2.97e-2 0.167
```

Among the patients in `SP` on day 5 who were also in `SP` the day before,
the state at admission hardly changes the probability of death in the next
two weeks (8.3% and 8.9% at 14 days). The patients who arrived in `SP` from
`NSP` were all admitted in `NSP`, so `ingreso_SP` is constant in that group:
its effect cannot be estimated, `lmc$notes` reports it, and both profiles get
the same estimate. The separation warning concerns the first-order estimate
(`Markov AJ`) and only the move `NIMV` $\to$ `Death`.

Pooling several landmarks (`pool = TRUE`) assumes that the landmark
probabilities do not change with the landmark day. The *landmark supermodel*
(van Houwelingen, 2007) relaxes it: the landmark day enters the formula as the
special variable `landmark`, so the pooled estimate can drift with it, and
predictions are given for the landmark days in `newdata`. The special variable
`step` (days since the landmark) allows covariate effects that change with
time, e.g. `~ ingreso_SP * step`.


```r
lms <- LMAJ2(dc, j = "SP", t = 3:9, nsteps = 14, B = 200, seed = 1, pool = TRUE,
             formula = ~ landmark, newdata = data.frame(landmark = c(3, 6, 9)))
subset(lms$prob, group %in% c("SP", "NSP", "LMAJ") & state == "Death" & step == 14)
#> # A tibble: 9 × 11
#>   group landmark profile n.subjects  step  time state estimate     se  lower  upper
#>   <chr>    <dbl> <chr>        <dbl> <int> <dbl> <chr>    <dbl>  <dbl>  <dbl>  <dbl>
#> 1 NSP         NA 1              168    14    17 Death   0.0876 0.0304 0.0384 0.157 
#> 2 NSP         NA 2              168    14    20 Death   0.132  0.0383 0.0475 0.182 
#> 3 NSP         NA 3              168    14    23 Death   0.165  0.0868 0.0281 0.343 
#> 4 SP          NA 1             1368    14    17 Death   0.0970 0.0186 0.0620 0.139 
#> 5 SP          NA 2             1368    14    20 Death   0.0608 0.0152 0.0321 0.0930
#> 6 SP          NA 3             1368    14    23 Death   0.0380 0.0149 0.0127 0.0697
#> 7 LMAJ        NA 1             1536    14    17 Death   0.0960 0.0167 0.0656 0.133 
#> 8 LMAJ        NA 2             1536    14    20 Death   0.0652 0.0147 0.0365 0.0963
#> 9 LMAJ        NA 3             1536    14    23 Death   0.0423 0.0148 0.0166 0.0753
```

In DIVINE the assumption does not hold. For the patients already in `SP` the
day before, the probability of dying within 14 days falls with the landmark
day: about 9.7% from day 3, 6.1% from day 6 and 3.8% from day 9. For those
who have just arrived from `NSP` it rises instead, from 8.8% to 16.5%,
although the intervals are wide. A simple pooled estimate would mix these
patients. The supermodel keeps most of the precision of pooling and does not
mix them.

# 8. First versus second order

## `as_tmat()`: the transition matrix for `mstate`

```r
as_tmat(object, ...)
```

Builds the transition matrix of the observed moves, in exactly the format of
`mstate::transMat()` (transitions numbered by rows), including moves that only
occur as a patient's first move. A first-order `mstate` analysis then uses the
same state space, in the same order, as the second-order model.


```r
as_tmat(d)
#>        to
#> from    NSP SP Recov NIMV IMV Disch Death
#>   NSP    NA  1    NA   NA  NA     2     3
#>   SP     NA NA     4    5   6    NA     7
#>   Recov  NA NA    NA   NA  NA     8     9
#>   NIMV   NA NA    10   NA  11    NA    12
#>   IMV    NA NA    13   NA  NA    NA    14
#>   Disch  NA NA    NA   NA  NA    NA    NA
#>   Death  NA NA    NA   NA  NA    NA    NA
```

## `as_msdata()`: the data in `mstate`'s format

```r
as_msdata(object, tmat = NULL, ...)
```

Converts the daily panel into an `msdata` object of `mstate` (one row per
patient, sojourn and possible transition), so that the standard
continuous-time analyses run on exactly the same data. The state of day $t$
is taken to occupy $[t, t + 1)$, and a patient censored after day $b$ is
censored at $b + 0.5$.


```r
ms <- as_msdata(d)
head(ms)
#> An object of class 'msdata'
#> 
#> Data:
#>   id from to trans Tstart Tstop time status
#> 1  1    1  2     1      0     7    7      1
#> 2  1    1  6     2      0     7    7      0
#> 3  1    1  7     3      0     7    7      0
#> 4  1    2  3     4      7     8    1      0
#> 5  1    2  4     5      7     8    1      1
#> 6  1    2  5     6      7     8    1      0
```

With this coding, `mstate::probtrans()` on a null Cox model reproduces the
first-order Aalen–Johansen estimator of `LMAJ2()` exactly, **provided ties
are handled with Breslow's method**. Daily data are full of ties, and the
default of `coxph()` (Efron) gives biased cumulative hazards here; it is
hard-coded in `mstate::LMAJ()`, so on daily data that function should not be
used as it is.


```r
strata <- survival::strata      # msfit() needs a literal strata() term
c0 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans),
                      data = ms, ties = "breslow")
pt <- mstate::probtrans(mstate::msfit(c0, trans = attr(ms, "trans")), predt = 5)
k  <- match("SP", estados)
at <- vapply(5 + 1:14, function(tt) max(which(pt[[k]]$time <= tt)), integer(1))
all.equal(pt[[k]][at, paste0("pstate", match("NIMV", estados))],
          lm5$prob$estimate[lm5$prob$group == "Markov AJ" & lm5$prob$state == "NIMV"])
#> [1] TRUE
```

## `P1est()`: the first-order model from the same data

```r
P1est(object, B = 200, conf.level = 0.95, seed = NULL)
```

The first-order model estimated from the **same patients and days** pools the
counts over the state at the previous time:

$$
\hat P^{(1)}_{j\ell} = \frac{\sum_h \sum_s \tilde N_{hj\ell}(s)}{\sum_h \sum_s \tilde Y_{hj}(s-1)}.
$$

It is the model under $H_0$ of `markov_test()` (it equals the `pooled` column
of its likelihood-ratio version). Given a `P2boot` object it reuses its
replicates.

**Why.** Pooling the counts over the previous state is the maximum
likelihood estimator under the first-order hypothesis (Anderson and Goodman,
1957). Being estimated from the same patients, days and time scale, it isolates
the effect of the order: a difference with the second-order model cannot come
from a different time scale or estimator.


```r
p1 <- P1est(bt)
round(p1$P, 3)
#>         NSP    SP Recov  NIMV   IMV Disch Death
#> NSP   0.843 0.024 0.000 0.000 0.000 0.129 0.003
#> SP    0.000 0.831 0.072 0.052 0.036 0.000 0.008
#> Recov 0.000 0.000 0.890 0.000 0.000 0.107 0.003
#> NIMV  0.000 0.000 0.099 0.790 0.100 0.000 0.011
#> IMV   0.000 0.000 0.030 0.000 0.943 0.000 0.027
#> Disch 0.000 0.000 0.000 0.000 0.000 1.000 0.000
#> Death 0.000 0.000 0.000 0.000 0.000 0.000 1.000
```

## `compare_order()` and `divergence()`

```r
compare_order(x, pt, h, j, l, nsteps = 9, conf.level = NULL)
divergence(x)
```

`compare_order()` compares, step by step, the second-order prediction for each
state at the previous time with the first-order prediction, which ignores it.
`pt` is a `P1est` fit with bootstrap replicates, or an `mstate::probtrans()`
object of a continuous-time first-order model computed with `predt = 1` on the
same states (see `as_tmat()`). The result is an `msm2pred` object with an
extra baseline curve. `divergence()` reports, for each state at the previous
time, the number of leading steps in which its interval does not overlap the
first-order interval (the **memory horizon**), the number of leading steps in
which the paired bootstrap interval of the difference excludes 0
(`diff_steps`, available when the baseline is `P1est()` of the same `P2boot`
fit) and the largest difference between the curves.


```r
co <- compare_order(bt, p1, h = c("NSP", "SP"), j = "SP", l = "NIMV")
divergence(co)
#>     h  n  s separated_steps diff_steps max_abs_diff
#> 1  SP NA NA               9          9      0.05486
#> 2 NSP  4  5               3          5      0.17188
plot(co, dualaxis = FALSE, xlab = "steps (n)", main = "SP -> NIMV: first versus second order")
```

<div class="figure" style="text-align: center">
<img src="figures/guide-compare-order-1.png" alt="plot of chunk compare-order"  />
<p class="caption">plot of chunk compare-order</p>
</div>

The first-order curve lies between the two second-order curves and represents
neither of them.

## `divergence_table()`: all transitions at once

```r
divergence_table(x, pt, nsteps = 9, min.h = 2, targets = NULL)
```

Applies `compare_order()` and `divergence()` to every current state reached
from at least `min.h` states at the previous time and to every target, and
sorts the result by the number of separated steps and the size of the
difference:


```r
head(divergence_table(bt, p1), 10)
#>        j     l    h  n  s separated_steps diff_steps max_abs_diff
#> 1     SP    SP   SP NA NA               9          9      0.08764
#> 2     SP   IMV   SP NA NA               9          9      0.07966
#> 3     SP  NIMV   SP NA NA               9          9      0.05486
#> 4     SP   IMV  NSP  8  9               7          9      0.13461
#> 5     SP    SP  NSP  5  6               4          7      0.21587
#> 6     SP Recov  NSP  5  6               4          5      0.06513
#> 7     SP  NIMV  NSP  4  5               3          5      0.17188
#> 8  Recov Recov NIMV  4  5               3          9      0.10974
#> 9  Recov Disch NIMV  4  5               3          9      0.10691
#> 10 Recov Recov  IMV  3  4               2          8      0.08832
```

For patients in `SP` who were already in `SP` at the previous time, the
first-order predictions of `IMV` and `NIMV` do not overlap the second-order
ones on any of the 9 days; for those who were in `NSP`, the differences reach
13 to 22 percentage points.

# 9. Methodological choices

| Choice | Why | Reference |
|---|---|---|
| Discrete time, second order | memory of one previous time with a manageable number of parameters | Besalú and Gómez Melis (2024) |
| Counting processes computed once | they are sufficient statistics of the model | Anderson and Goodman (1957) |
| Relative probability estimator only | more efficient than the conditional probability estimator | Najera-Zuloaga et al. (2025) |
| Logit intervals as an option | Wald intervals behave poorly near 0 or 1 | Brown, Cai and DasGupta (2001) |
| Prediction through the chain on pairs | exact, linear in the horizon | Benson, Gleich and Lim (2017) |
| First overlap of the intervals | the criterion of the methods paper | Najera-Zuloaga et al. (2025) |
| Bootstrap of whole patients | patients are the independent units | Davison and Hinkley (1997); Field and Welsh (2007) |
| Percentile intervals for $n$-step predictions | non-linear functions of all the estimates | Efron and Tibshirani (1993) |
| Paired test of the difference between curves | overlap of intervals is conservative | Schenker and Gentleman (2001) |
| Log-rank test of the order, stratified by time (default) | valid when probabilities change with time | Mantel and Haenszel (1959); Titman and Putter (2022) |
| Likelihood-ratio and Wald tests of the order | classical tests of Markov order; heterogeneity of estimates | Anderson and Goodman (1957); Cochran (1954) |
| Landmark Aalen–Johansen by history | no Markov assumption | Putter and Spitoni (2018) |
| Several landmarks stacked | precision when the probabilities change little with the landmark | van Houwelingen (2007) |
| Landmark supermodel (`~ landmark`, `step`) | pooled estimates that drift with the landmark day; time-varying effects | van Houwelingen (2007) |
| Covariates in the landmark subsample | adjusted predictions without the Markov assumption | Hoff et al. (2019) |
| Holm adjustment | many transitions tested at once | Holm (1979) |
| First-order model from the same counts | maximum likelihood under $H_0$; isolates the effect of the order | Anderson and Goodman (1957) |
| Cloglog hazard regression per destination | discrete-time analogue of Cox; valid marginal likelihoods | Prentice and Gloeckler (1978); Varin, Reid and Firth (2011) |
| Time `s` and duration `d` in the baseline | non-homogeneous and semi-Markov hazards | Allison (1982); Putter, Fiocco and Geskus (2007) |
| Multinomial logit as an option | predicted probabilities always sum to one | Agresti (2013); Tutz and Schmid (2016) |
| Breslow ties when using `mstate` on daily data | Efron's correction biases the cumulative hazards with many ties | de Wreede, Fiocco and Putter (2011) |
| Cluster-robust standard errors | correlation within patient beyond the model | Liang and Zeger (1986) |
| Histories with fewer than 5 moves keep the RPE in `P2reg_all()` | too few events per parameter for a regression | Vittinghoff and McCulloch (2007) |
| `mstate` formats (`probtrans`, `transMat`) | direct use with first-order analyses | de Wreede, Fiocco and Putter (2011) |
| Tables handled with the tidyverse and returned as tibbles; tensors as arrays | readable data handling; the predictions are linear algebra | Wickham et al. (2019) |

# 10. Summary

| Question | Function |
|---|---|
| How do I build the daily panel from my raw data? | `msprep2()`, `rnd()` |
| What are the counts? | `prep2()`, `summary()` |
| What is $P_{hj\ell}$? | `P2est()`, `P2boot()` |
| Where will a patient be in $n$ days? | `ckequations()`, `probtrans2()` |
| Does the state at the previous time matter, and for how long? | `compare2()`, `overlap_step()`, `markov_test()`, `LMAJ2()` |
| How do covariates, time and duration act? | `P2reg()`, `P2reg_all()` |
| How wrong is a first-order model? | `P1est()`, `compare_order()`, `divergence()`, `divergence_table()`, `as_tmat()` |

# References

Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.). Wiley.

Allison, P. D. (1982). Discrete-time methods for the analysis of event
histories. *Sociological Methodology*, 13, 61–98.

Anderson, T. W. and Goodman, L. A. (1957). Statistical inference about Markov
chains. *The Annals of Mathematical Statistics*, 28(1), 89–110.

Benson, A. R., Gleich, D. F. and Lim, L.-H. (2017). The spacey random walk: a
stochastic process for higher-order data. *SIAM Review*, 59(2), 321–345.

Besalú, M. and Gómez Melis, G. (2024). Second order Markov multistate models.
*SORT*, 48(2), 209–234.

Billingsley, P. (1961). Statistical methods in Markov chains. *The Annals of
Mathematical Statistics*, 32(1), 12–40.

Brown, L. D., Cai, T. T. and DasGupta, A. (2001). Interval estimation for a
binomial proportion. *Statistical Science*, 16(2), 101–133.

Cochran, W. G. (1954). The combination of estimates from different
experiments. *Biometrics*, 10(1), 101–129.

Davison, A. C. and Hinkley, D. V. (1997). *Bootstrap Methods and their
Application*. Cambridge University Press.

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*.
Chapman and Hall.

Field, C. A. and Welsh, A. H. (2007). Bootstrapping clustered data. *Journal
of the Royal Statistical Society: Series B*, 69(3), 369–390.

Hoff, R., Putter, H., Mehlum, I. S. and Gran, J. M. (2019). Landmark
estimation of transition probabilities in non-Markov multi-state models with
covariates. *Lifetime Data Analysis*, 25(4), 660–680.

Holm, S. (1979). A simple sequentially rejective multiple test procedure.
*Scandinavian Journal of Statistics*, 6(2), 65–70.

Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13–22.

Mantel, N. and Haenszel, W. (1959). Statistical aspects of the analysis of
data from retrospective studies of disease. *Journal of the National Cancer
Institute*, 22(4), 719–748.

Najera-Zuloaga, J., Besalú, M. and Gómez Melis, G. (2025). Second-order Markov
multistate models: nonparametric estimation and inference. Manuscript
submitted for publication.

Prentice, R. L. and Gloeckler, L. A. (1978). Regression analysis of grouped
survival data with application to breast cancer data. *Biometrics*, 34(1),
57–67.

Putter, H., Fiocco, M. and Geskus, R. B. (2007). Tutorial in biostatistics:
competing risks and multi-state models. *Statistics in Medicine*, 26(11),
2389–2430.

Putter, H. and Spitoni, C. (2018). Non-parametric estimation of transition
probabilities in non-Markov multi-state models: the landmark Aalen–Johansen
estimator. *Statistical Methods in Medical Research*, 27(7), 2081–2092.

Schenker, N. and Gentleman, J. F. (2001). On judging the significance of
differences by examining the overlap between confidence intervals. *The
American Statistician*, 55(3), 182–186.

Titman, A. C. and Putter, H. (2022). General tests of the Markov property in
multi-state models. *Biostatistics*, 23(2), 380–396.

Tutz, G. and Schmid, M. (2016). *Modeling Discrete Time-to-Event Data*.
Springer.

van Houwelingen, H. C. (2007). Dynamic prediction by landmarking in event
history analysis. *Scandinavian Journal of Statistics*, 34(1), 70–85.

Varin, C., Reid, N. and Firth, D. (2011). An overview of composite likelihood
methods. *Statistica Sinica*, 21(1), 5–42.

Vittinghoff, E. and McCulloch, C. E. (2007). Relaxing the rule of ten events
per variable in logistic and Cox regression. *American Journal of
Epidemiology*, 165(6), 710–718.

Wickham, H. et al. (2019). Welcome to the tidyverse. *Journal of Open Source
Software*, 4(43), 1686.

de Wreede, L. C., Fiocco, M. and Putter, H. (2011). mstate: an R package for
the analysis of competing risks and multi-state models. *Journal of
Statistical Software*, 38(7), 1–30.
