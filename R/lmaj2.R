#' Landmark Aalen-Johansen estimates by history, and their difference from the first-order estimate
#'
#' Estimates, non-parametrically and without assuming the Markov property or time homogeneity, the probability of being in each state \eqn{k} at time \eqn{t + n} for the subjects who are in state \eqn{j} at the landmark time \eqn{t}, separately for every history \eqn{h},
#' \deqn{P_{hjk}(t, t+n) = P(X_{t+n} = k \mid X_t = j,\ \mathrm{history} = h), \qquad n = 1, \ldots, nsteps,}
#' together with the two history-blind (first-order) estimates, and the difference between every history and the first-order estimate with a bootstrap confidence interval.
#'
#' The history is the state at the previous time, \eqn{X_{t-1} = h}, as in the second-order model of \code{\link{P2est}} (Besalu and Gomez Melis, 2024): the groups compare the subjects who have just arrived in \eqn{j} from each state \eqn{h} with those who were already in \eqn{j} (\eqn{h = j}).
#'
#' For every group the estimate is the discrete-time Aalen-Johansen estimator (the product of the empirical one-step transition matrices, \eqn{\hat P(t, t+n) = \prod_{v=t+1}^{t+n} \hat T(v)} with \eqn{\hat T_{ab}(v)} the proportion of the group's subjects at risk in \eqn{a} at \eqn{v-1} that are in \eqn{b} at \eqn{v}) computed on the subjects of that group only, starting from \eqn{j} at \eqn{t}. Restricting the estimator to the subjects in \eqn{j} at \eqn{t} (and in history \eqn{h}) is the landmark Aalen-Johansen estimator of Putter and Spitoni (2018): it estimates the state occupation probabilities of that subgroup consistently whether or not the process is Markov, under independent right censoring (Datta and Satten, 2001). It handles right censoring (a subject leaves the risk sets after its last observation) and makes no assumption on how the probabilities change with time.
#'
#' The groups returned are:
#' \itemize{
#'   \item one group per history \eqn{h}: the subjects in \eqn{j} at \eqn{t} with that history (second-order, landmark);
#'   \item \code{"LMAJ"}: all the subjects in \eqn{j} at \eqn{t}, whatever their history (the first-order landmark estimate, valid without the Markov assumption; Putter and Spitoni, 2018);
#'   \item \code{"Markov AJ"}: the Aalen-Johansen estimate under the first-order Markov assumption, which uses the transitions of \emph{all} subjects at risk after \eqn{t}, whatever state they occupied at \eqn{t} (the estimate of \code{mstate::probtrans()} in discrete time; Aalen and Johansen, 1978).
#' }
#' The difference \eqn{P_{hjk}(t, t+n) - P_{jk}(t, t+n)} between each history and the \code{baseline} is the effect of conditioning on the history, the quantity the research plan proposes to report with its 95\% confidence interval. Confidence intervals are percentile intervals of a subject-level bootstrap: whole subjects are resampled, and all the groups are recomputed on the same resample, so that the interval of a difference accounts for the overlap between a history group and the first-order population (a paired bootstrap; Efron and Tibshirani, 1993; Davison and Hinkley, 1997).
#'
#' Subjects in \eqn{j} at \eqn{t} whose follow-up ends at \eqn{t} have no information after the landmark and are left out (censored at \eqn{t}). Consecutive observations are treated as consecutive time steps, as in \code{\link{prep2}}.
#'
#' @section Several landmarks:
#' \code{t} can hold several landmark times. With \code{pool = FALSE} (default) every landmark is estimated separately, from the same bootstrap resamples, so that estimates at different landmarks can be compared. With \code{pool = TRUE} the landmark data sets are stacked on the time scale of the time since the landmark, \eqn{n = 1, \ldots, nsteps}, and a single estimate is computed from the summed counts (a subject in \eqn{j} at several landmarks contributes once per landmark). This is the "stacked" landmark data set of van Houwelingen (2007): it estimates \eqn{P(X_{t+n} = k \mid X_t = j, X_{t-1} = h)} averaged over the landmarks, weighted by the numbers at risk, and it is consistent for the common value when this probability does not change with \eqn{t} over the landmarks used; it then gains much precision over a single landmark. The subject-level bootstrap accounts for the repeated use of the same subjects.
#'
#' When the probability does change with \eqn{t}, the landmark time can be added as a covariate of the pooled estimate, \code{formula = ~ landmark} (with \code{newdata} giving the landmark times to predict for): the "landmark supermodel" of van Houwelingen (2007) and van Houwelingen and Putter (2012, ch. 7), in which the regression models of the section "Covariates" are fitted to the stacked data with the landmark time \eqn{t_m} as one more covariate. A linear effect of calendar time \eqn{u = t_m + n} on the log-odds of a move is exactly of this form, because its part in \eqn{n} is absorbed by the per-step baselines \eqn{\alpha_{ac}(n)}; smooth effects such as \code{~ landmark + I(landmark^2)} or \code{~ splines::ns(landmark, 2)} can be used too. The column \code{time} of the result is then the profile's landmark plus the step.
#'
#' @section Covariates:
#' With a \code{formula} of baseline covariates, the estimates are computed for the covariate profiles of \code{newdata}. Within each group of subjects (each history, \code{"LMAJ"} and \code{"Markov AJ"}) and for each state \eqn{a} occupied after the landmark, the next state of the subjects at risk in \eqn{a} at step \eqn{n} follows a multinomial logit
#' \deqn{P(X_{t+n} = c \mid X_{t+n-1} = a, Z) = \frac{\exp(\alpha_{ac}(n) + Z'\beta_{ac})}{\sum_{c'} \exp(\alpha_{ac'}(n) + Z'\beta_{ac'})},}
#' with a free baseline \eqn{\alpha_{ac}(n)} for every step (the discrete-time counterpart of the non-parametric baseline hazard of a Cox model; it is \eqn{-\infty}, i.e. probability 0, where no move to \eqn{c} is observed) and covariate effects \eqn{\beta_{ac}} common to the steps (\eqn{\beta_{aa} = 0}: staying is the reference). The predicted one-step matrices of each profile are multiplied as in the Aalen-Johansen estimator. These are regression models for the transition probabilities of the landmark subsample, conditional on the state occupied at the previous step and on \eqn{Z} but not on the rest of the past (partly conditional, "working" models); as for the landmark Aalen-Johansen estimator, the product estimates \eqn{P(X_{t+n} = k \mid X_t = j, X_{t-1} = h, Z)} without the Markov assumption when these partly conditional models are correctly specified, and it reduces to the landmark Aalen-Johansen estimator without covariates. It follows the idea of the landmark estimation with covariates of Hoff et al. (2019) (regression models fitted to the landmark subsample and combined into transition probabilities), written in discrete time with multinomial logit models, which keep every predicted row a probability distribution. Covariate effects are estimated only for moves with at least \code{min.events} events in the group (the others have \eqn{\beta = 0}); columns of the design that are not estimable in a group (constant there, a function of the step only, or collinear with other columns; pivoted QR decomposition of the weighted design including the step indicators) are dropped and reported in \code{notes}. With \code{formula = ~1} the estimates are exactly those without covariates. The step since the landmark is available as the variable \code{step}: terms in \code{step} alone are absorbed by the baselines (and dropped without a note), but interactions such as \code{~ age * step} or \code{~ age + age:log(step)} let the covariate effects change with the time since the landmark (the "time-dependent effects" of the landmark supermodel). \code{newdata} must not contain \code{step}: every profile is predicted at every step. A categorical covariate can also be handled without any model by fitting \code{LMAJ2()} to the subjects of each level (\code{prep2()} of the subset).
#'
#' @param object An "msm2data" object from \code{\link{prep2}}.
#' @param j The current state at the landmark time (label or index).
#' @param t The landmark time or times, on the time scale of the panel (e.g. the day since admission).
#' @param nsteps Number of time units after the landmark (default 9).
#' @param h Optional histories to keep (labels); by default every observed history with at least \code{min.n} subjects at the landmark (counting every landmark).
#' @param baseline First-order estimate the histories are compared with: \code{"LMAJ"} (default; landmark, valid without the Markov assumption) or \code{"Markov AJ"}.
#' @param pool If \code{TRUE} and \code{t} has several landmarks, stack them into one estimate (see the section "Several landmarks"). Default \code{FALSE}.
#' @param formula Optional one-sided formula of baseline covariates of \code{object} (built with \code{prep2(..., covariates = )}), which can also use the special variables \code{landmark} (the landmark time; only with \code{pool = TRUE} and several landmarks) and \code{step} (the step since the landmark); see the sections "Covariates" and "Several landmarks".
#' @param newdata Data frame of covariate profiles (one row per profile) for which the estimates are given, with the variables of \code{formula} (including \code{landmark} if used, but not \code{step}); required when \code{formula} has variables other than \code{step}.
#' @param min.events Minimum number of moves to a state, within a group, for its covariate effects to be estimated (default 5).
#' @param B Number of bootstrap replicates (default 200; 0 for point estimates only).
#' @param conf.level Confidence level. Default 0.95.
#' @param min.n Minimum number of subjects of a history at the landmark (default 5).
#' @param seed Optional integer seed for the bootstrap.
#' @return An object of class "LMAJ2", a list with
#'   \code{prob} (tibble: \code{group, landmark, n.subjects, step, time, state, estimate, se, lower, upper}, and \code{profile} with covariates; \code{landmark} and \code{time} are \code{NA} when the landmarks are pooled, except that \code{time} is the profile's landmark plus the step when \code{formula} uses \code{landmark}; \code{n.subjects} counts the subjects at the landmark once per landmark),
#'   \code{diff} (tibble: \code{group, baseline, landmark, [profile,] step, time, state, diff, se, lower, upper}; empty without bootstrap),
#'   \code{boot} (matrix of replicate estimates, one row per row of \code{prob} and one column per replicate, or \code{NULL}),
#'   \code{notes} (with covariates: covariates not estimable in a group, and moves with separation; or \code{NULL}), and \code{j, t, pool, nsteps, baseline, histories, formula, newdata, min.events, states, conf.level, B}.
#' @section Why the landmark Aalen-Johansen estimator:
#' The homogeneous second-order model of \code{\link{P2est}} and \code{\link{ckequations}} predicts \eqn{P_{hjk}(t, t+n)} by assuming that the one-step probabilities neither depend on time nor on the history beyond the previous state. The landmark estimator needs neither assumption, so it serves both as the non-parametric estimate the research plan asks for (the landmark Aalen-Johansen estimator by history of Titman and Putter, 2022, and Putter and Spitoni, 2018) and as a check of the model-based predictions: the two should agree when the homogeneous second-order model is right. Its cost is variance: only the subjects in \eqn{j} at \eqn{t} with history \eqn{h} are used.
#' @seealso \code{\link{markov_test}}, \code{\link{ckequations}}, \code{\link{compare_order}}
#' @references
#' Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. \emph{Scandinavian Journal of Statistics}, 5(3), 141-150.
#'
#' Besalu, M. and Gomez Melis, G. (2024). Second order Markov multistate models. \emph{SORT}, 48(2), 209-234.
#'
#' Datta, S. and Satten, G. A. (2001). Validity of the Aalen-Johansen estimators of stage occupation probabilities and Nelson-Aalen estimators of integrated transition hazards for non-Markov models. \emph{Statistics & Probability Letters}, 55(4), 403-411.
#'
#' Davison, A. C. and Hinkley, D. V. (1997). \emph{Bootstrap Methods and their Application}. Cambridge University Press.
#'
#' Efron, B. and Tibshirani, R. J. (1993). \emph{An Introduction to the Bootstrap}. Chapman & Hall.
#'
#' Hoff, R., Putter, H., Mehlum, I. S. and Gran, J. M. (2019). Landmark estimation of transition probabilities in non-Markov multi-state models with covariates. \emph{Lifetime Data Analysis}, 25(4), 660-680.
#'
#' McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. In P. Zarembka (ed.), \emph{Frontiers in Econometrics}, 105-142. Academic Press.
#'
#' Putter, H. and Spitoni, C. (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models: the landmark Aalen-Johansen estimator. \emph{Statistical Methods in Medical Research}, 27(7), 2081-2092.
#'
#' Titman, A. C. and Putter, H. (2022). General tests of the Markov property in multi-state models. \emph{Biostatistics}, 23(2), 380-396.
#'
#' van Houwelingen, H. C. (2007). Dynamic prediction by landmarking in event history analysis. \emph{Scandinavian Journal of Statistics}, 34(1), 70-85.
#'
#' van Houwelingen, H. C. and Putter, H. (2012). \emph{Dynamic Prediction in Clinical Survival Analysis}. Chapman & Hall/CRC.
#' @examples
#' st <- c("A", "B", "C")   # C is absorbing
#' tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
#' tens["A", "A", ] <- 0.7; tens["A", "B", ] <- 0.3
#' tens["B", "B", "A"] <- 0.6; tens["B", "C", "A"] <- 0.4
#' tens["B", "B", "B"] <- 0.3; tens["B", "C", "B"] <- 0.7
#' tens["C", "C", ] <- 1
#' first <- matrix(0, 3, 3, dimnames = list(st, st))
#' first["A", c("A", "B")] <- c(0.7, 0.3)
#'
#' set.seed(1)
#' d <- prep2(simulate2(1000, tens, first, init = c(A = 1, B = 0, C = 0)))
#' lm <- LMAJ2(d, j = "B", t = 3, nsteps = 5, B = 100, seed = 1)
#' lm
#' subset(lm$diff, state == "C")   # just arrived in B (h = A) versus all subjects in B
#' plot(lm, state = "C")
#'
#' # several landmarks, stacked
#' lp <- LMAJ2(d, j = "B", t = 2:5, nsteps = 5, B = 100, seed = 1, pool = TRUE)
#' plot(lp, state = "C")
#'
#' # a baseline covariate (no effect in this simulation)
#' set.seed(2)
#' pan <- simulate2(1000, tens, first, init = c(A = 1, B = 0, C = 0))
#' pan$age <- stats::rnorm(1000, 60, 10)[pan$id]
#' dc <- prep2(pan, covariates = "age")
#' lc <- LMAJ2(dc, j = "B", t = 3, nsteps = 5, B = 50, seed = 1,
#'             formula = ~ age, newdata = data.frame(age = c(50, 70)))
#' subset(lc$prob, state == "C" & step == 2)
#' @export
LMAJ2 <- function(object, j, t, nsteps = 9L, h = NULL,
                  baseline = c("LMAJ", "Markov AJ"), pool = FALSE,
                  formula = NULL, newdata = NULL, min.events = 5,
                  B = 200, conf.level = 0.95, min.n = 5, seed = NULL) {

  # Check the arguments.
  stopifnot(inherits(object, "msm2data"))
  if (is.null(object$moves))
    stop("`object` has no `moves`; rebuild it with prep2() of this version.", call. = FALSE)
  baseline <- match.arg(baseline)
  .check_conf_level(conf.level)
  if (!is.numeric(t) || !length(t) || anyNA(t)) stop("`t` must be one or more landmark times.", call. = FALSE)
  if (nsteps < 1L) stop("`nsteps` must be >= 1.", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || B < 0) stop("`B` must be a single number >= 0.", call. = FALSE)
  if (!is.logical(pool) || length(pool) != 1L || is.na(pool)) stop("`pool` must be TRUE or FALSE.", call. = FALSE)
  nsteps <- as.integer(nsteps)
  states <- object$states
  M <- length(states)
  ji <- .resolve(j, states)
  if (is.na(ji)) stop("`j` not found in the state space.", call. = FALSE)
  jlab <- states[ji]
  landmarks <- sort(unique(t))

  # Covariates: a one-sided formula of baseline covariates of `object`, and the profiles to predict for.
  regr <- !is.null(formula)
  if (!regr && !is.null(newdata)) stop("`newdata` needs a `formula`.", call. = FALSE)
  if (regr) {
    if (!inherits(formula, "formula") || length(formula) != 2L)
      stop("`formula` must be one-sided, e.g. ~ age + sex.", call. = FALSE)
    special <- c("landmark", "step")
    clash <- intersect(special, object$covariates)
    if (length(clash))
      stop("`landmark` and `step` are reserved names in `formula` (the landmark time and the step since the landmark); ",
           "rename the covariate(s) ", paste(clash, collapse = ", "), ".", call. = FALSE)
    if ("landmark" %in% all.vars(formula) && !(pool && length(landmarks) > 1L))
      stop("`landmark` in `formula` needs several landmarks pooled (pool = TRUE).", call. = FALSE)
    if (!is.null(newdata) && "step" %in% names(newdata))
      stop("`newdata` must not contain `step`: the estimates are given for every step.", call. = FALSE)
    miss <- setdiff(all.vars(formula), c(object$covariates, special))
    if (length(miss))
      stop("`formula` uses variable(s) that are not covariates of `object` (build it with prep2(..., covariates = )): ",
           paste(miss, collapse = ", "), call. = FALSE)
    if (is.null(newdata)) {
      if (length(setdiff(all.vars(formula), "step")))
        stop("Give the covariate profiles to predict for in `newdata`.", call. = FALSE)
      newdata <- data.frame(row.names = "1")
    }
    if (!is.data.frame(newdata) || !nrow(newdata))
      stop("`newdata` must be a data frame with at least one row.", call. = FALSE)
    if (!all(setdiff(all.vars(formula), "step") %in% names(newdata)))
      stop("`newdata` must contain the variables of `formula` (other than `step`).", call. = FALSE)
  }
  profiles <- if (regr) {
    rn <- rownames(newdata)
    if (is.null(rn) || identical(rn, as.character(seq_len(nrow(newdata))))) as.character(seq_len(nrow(newdata))) else rn
  } else NA_character_
  P <- length(profiles)

  # Landmark data: for every landmark t_m, the subjects in j at t_m with an observed next state, their history X_{t_m - 1}, and the moves of every subject in the window (t_m, t_m + nsteps], on the scale of the step since the landmark. Landmarks are stacked (one block of rows per landmark); a subject can appear in several.
  mv <- object$moves
  blocks <- lapply(seq_along(landmarks), function(m) {
    tm <- landmarks[m]
    start <- mv[mv$s == tm + 1 & as.character(mv$j) == jlab, ]
    win <- mv[mv$s > tm & mv$s <= tm + nsteps, ]
    if (!nrow(win)) return(NULL)
    hist <- stats::setNames(as.character(start$h), as.character(start$id))
    win$.m <- m
    win$.v <- as.integer(win$s - tm)
    win$.inlm <- as.character(win$id) %in% names(hist)
    win$.hist <- unname(hist[as.character(win$id)])
    win$.entry <- win$.inlm & win$.v == 1L        # one row per landmark entry
    win
  })
  rows <- do.call(rbind, blocks)
  if (!is.null(rows)) {
    rows$landmark <- landmarks[rows$.m]           # special variables of `formula`
    rows$step <- rows$.v
  }
  if (is.null(rows) || !any(rows$.entry))
    stop("Nobody is observed in '", jlab, "' at t = ", paste(landmarks, collapse = ", "),
         " with a next observation.", call. = FALSE)
  ids <- unique(rows$id)
  subj <- match(rows$id, ids)
  v <- rows$.v
  a <- match(as.character(rows$j), states)
  b <- match(as.character(rows$l), states)

  # Histories: every history with at least min.n landmark entries (over all landmarks), or those requested.
  ent <- rows[rows$.entry, ]
  hcount <- table(ent$.hist[!is.na(ent$.hist)])
  hs <- if (is.null(h)) names(hcount)[hcount >= min.n] else intersect(as.character(h), names(hcount))
  if (!length(hs))
    warning("No history has >= min.n subjects at the landmark; only the first-order estimates are returned.", call. = FALSE)
  groups <- c(hs, "LMAJ", "Markov AJ")

  # Units of estimation: every landmark separately, or all of them stacked (pool = TRUE). Cells = group x unit.
  units <- if (pool) list(seq_along(landmarks)) else as.list(seq_along(landmarks))
  unit_lab <- if (pool) NA_real_ else landmarks
  cells <- expand.grid(g = seq_along(groups), u = seq_along(units))
  member <- vapply(seq_len(nrow(cells)), function(cc) {
    g <- groups[cells$g[cc]]
    in_u <- rows$.m %in% units[[cells$u[cc]]]
    in_g <- if (g == "Markov AJ") rep(TRUE, nrow(rows)) else if (g == "LMAJ") rows$.inlm
            else rows$.inlm & !is.na(rows$.hist) & rows$.hist == g
    in_u & in_g
  }, logical(nrow(rows)))
  member <- matrix(member, nrow(rows))
  n_entries <- vapply(seq_len(nrow(cells)), function(cc)
    if (groups[cells$g[cc]] == "Markov AJ")
      length(unique(paste(rows$id, rows$.m)[member[, cc]]))
    else sum(member[, cc] & rows$.entry), numeric(1))

  # Design matrix of the covariates (no intercept: the per-step baselines play its role) and of the profiles.
  X <- Xnew <- NULL
  quiet <- character()
  if (regr) {
    tt <- stats::terms(formula)
    mf <- stats::model.frame(tt, rows, na.action = stats::na.pass)
    X <- stats::model.matrix(tt, mf)
    if (anyNA(X)) stop("Missing values in the covariates of `formula`.", call. = FALSE)
    keep <- colnames(X) != "(Intercept)"
    # columns that depend on the step only are absorbed by the per-step baselines: dropped without a note
    tv <- lapply(attr(tt, "term.labels"), \(lab) all.vars(stats::reformulate(lab)))
    step_only <- vapply(attr(X, "assign"), \(k) k > 0 && all(tv[[k]] == "step"), logical(1))
    quiet <- colnames(X)[step_only]
    X <- X[, keep, drop = FALSE]
    # profiles x steps x columns: newdata repeated at every step (`step` may enter the formula)
    nd <- newdata[rep(seq_len(P), nsteps), , drop = FALSE]
    nd$step <- rep(seq_len(nsteps), each = P)
    mfn <- stats::model.frame(stats::delete.response(attr(mf, "terms")), nd, xlev = stats::.getXlevels(tt, mf), na.action = stats::na.pass)
    Xn <- stats::model.matrix(tt, mfn, contrasts.arg = attr(stats::model.matrix(tt, mf), "contrasts"))[, keep, drop = FALSE]
    Xnew <- array(Xn, c(P, nsteps, ncol(X)), dimnames = list(NULL, NULL, colnames(X)))
  }
  key <- a + (b - 1L) * M + (v - 1L) * M * M          # position in an M x M x nsteps array
  flags <- new.env()
  flags$sep <- FALSE
  flags$collect <- TRUE
  flags$notes <- list()

  # Estimates of every cell (and profile) for one vector of subject weights (1 for the data, the bootstrap counts for a replicate): (cells x profiles) x steps x states.
  estimate_all <- function(wsub) {
    wrow <- wsub[subj]
    out <- array(NA_real_, c(nrow(cells) * P, nsteps, M))
    for (cc in seq_len(nrow(cells))) {
      w <- wrow * member[, cc]
      if (groups[cells$g[cc]] != "Markov AJ" && sum(w[v == 1L & rows$.inlm]) == 0) next   # nobody of the group in this resample
      idx <- (cc - 1L) * P + seq_len(P)
      if (!regr) {
        out[idx, , ] <- .aj_discrete(w, key, M, nsteps, ji)
      } else {
        res <- .aj_regression(w, a, b, v, X, Xnew, M, nsteps, ji, min.events, quiet)
        if (res$separation) flags$sep <- TRUE
        if (flags$collect && !is.null(res$notes))
          flags$notes[[length(flags$notes) + 1L]] <- cbind(group = groups[cells$g[cc]],
                                                          landmark = unit_lab[cells$u[cc]], res$notes)
        out[idx, , ] <- res$prob
      }
    }
    out
  }
  est <- estimate_all(rep(1, length(ids)))
  sep_data <- flags$sep
  flags$collect <- FALSE
  notes <- if (length(flags$notes)) {
    nt <- do.call(rbind, flags$notes)
    nt$from <- states[nt$from]
    nt$to <- states[nt$to]
    tibble::as_tibble(nt)
  } else NULL

  # Subject-level bootstrap: the same resample for every group, landmark and profile (paired).
  boot <- NULL
  if (B > 0) {
    if (!is.null(seed)) set.seed(seed)
    nid <- length(ids)
    rb <- vapply(seq_len(B), \(r) estimate_all(tabulate(sample.int(nid, nid, replace = TRUE), nid)),
                 array(0, c(nrow(cells) * P, nsteps, M)))
  }
  if (sep_data) {
    sp <- notes[notes$issue == "separation", ]
    warning("Some regression models of the landmark data did not converge or have very large coefficients ",
            "(probably separation: the covariates predict some moves perfectly), so their predictions are unreliable: ",
            paste0(sp$group, ifelse(is.na(sp$landmark), "", paste0("@", sp$landmark)), " ", sp$from, "->", sp$to,
                   collapse = "; "),
            ". Use fewer covariates or a larger `min.events`.", call. = FALSE)
  }

  # Long table of the estimates (one row per group, landmark, profile, step and state), with bootstrap standard errors and percentile intervals; `boot` holds the replicates of every row, in the same order.
  lm_prof <- regr && "landmark" %in% all.vars(formula)      # pooled supermodel: each profile has its landmark time
  grid <- expand.grid(k = seq_len(M), n = seq_len(nsteps), p = seq_len(P), cc = seq_len(nrow(cells)))
  ci <- (grid$cc - 1L) * P + grid$p
  prob <- tibble::tibble(group = groups[cells$g[grid$cc]],
                         landmark = unit_lab[cells$u[grid$cc]],
                         profile = profiles[grid$p],
                         n.subjects = n_entries[grid$cc],
                         step = grid$n,
                         time = if (lm_prof) newdata$landmark[grid$p] + grid$n else unit_lab[cells$u[grid$cc]] + grid$n,
                         state = states[grid$k],
                         estimate = est[cbind(ci, grid$n, grid$k)])
  alpha <- (1 - conf.level) / 2
  q <- function(x, p) if (all(is.na(x))) NA_real_ else stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  if (B > 0) {
    boot <- matrix(rb[cbind(rep(ci, B), rep(grid$n, B), rep(grid$k, B), rep(seq_len(B), each = nrow(grid)))],
                   nrow(grid), B)
    prob$se <- apply(boot, 1L, \(x) if (sum(!is.na(x)) > 1) stats::sd(x, na.rm = TRUE) else NA_real_)
    prob$lower <- apply(boot, 1L, q, p = alpha)
    prob$upper <- apply(boot, 1L, q, p = 1 - alpha)
  } else {
    prob$se <- prob$lower <- prob$upper <- NA_real_
  }
  if (!regr) prob$profile <- NULL

  # Difference of every history from the first-order baseline (same landmark, profile, step and state), with the percentile interval of the paired replicate differences.
  diff <- tibble::tibble(group = character(), baseline = character(), landmark = numeric(), step = integer(),
                         time = numeric(), state = character(), diff = numeric(), se = numeric(),
                         lower = numeric(), upper = numeric())
  if (regr) diff <- tibble::add_column(diff, profile = character(), .after = "landmark")
  if (!is.null(boot) && length(hs)) {
    hrow <- which(prob$group %in% hs)
    cellkey <- paste(prob$landmark, if (regr) prob$profile else NA, prob$step, prob$state)
    brow <- match(cellkey[hrow], cellkey[prob$group == baseline])
    brow <- which(prob$group == baseline)[brow]
    dd <- boot[hrow, , drop = FALSE] - boot[brow, , drop = FALSE]
    diff <- tibble::tibble(group = prob$group[hrow], baseline = baseline, landmark = prob$landmark[hrow],
                           profile = if (regr) prob$profile[hrow] else NULL,
                           step = prob$step[hrow], time = prob$time[hrow], state = prob$state[hrow],
                           diff = prob$estimate[hrow] - prob$estimate[brow],
                           se = apply(dd, 1L, \(x) if (sum(!is.na(x)) > 1) stats::sd(x, na.rm = TRUE) else NA_real_),
                           lower = apply(dd, 1L, q, p = alpha),
                           upper = apply(dd, 1L, q, p = 1 - alpha))
  }

  structure(list(prob = prob, diff = diff, boot = boot, j = jlab, t = landmarks, pool = pool,
                 nsteps = nsteps, baseline = baseline, histories = hs,
                 n.subjects = stats::setNames(n_entries, paste(groups[cells$g], unit_lab[cells$u], sep = "@")),
                 n.ids = length(ids), formula = formula, newdata = if (regr) newdata, notes = notes,
                 min.events = min.events, states = states, conf.level = conf.level, B = B),
            class = "LMAJ2")
}

# internal: landmark Aalen-Johansen estimator with covariates, for one group of rows (weights w) -> list(prob = P x nsteps x M array of state occupation probabilities for the P profiles of Xnew, separation = flag). For every from-state a, the next state of the rows in a follows a multinomial logit with one free baseline per step since the landmark and destination, and covariate effects common to the steps (see .aj_cl_fit()); the predicted one-step matrices of each profile are multiplied from a point mass in ji. From-states (or steps) with nobody at risk keep the identity, as in the Aalen-Johansen estimator.
.aj_regression <- function(w, a, b, v, X, Xnew, M, nsteps, ji, min.events, quiet = character()) {
  P <- dim(Xnew)[1L]
  Tm <- array(0, c(P, nsteps, M, M))
  for (k in seq_len(M)) Tm[, , k, k] <- 1
  sep <- FALSE
  notes <- list()
  for (af in sort(unique(a[w > 0]))) {
    r <- which(w > 0 & a == af)
    fit <- .aj_cl_fit(w[r], b[r], v[r], X[r, , drop = FALSE], af, M, nsteps, min.events)
    sep <- sep || fit$separation
    al <- setdiff(fit$aliased, quiet)
    if (length(al))
      notes[[length(notes) + 1L]] <- data.frame(from = af, to = NA_integer_, issue = "not estimable",
                                                terms = paste(al, collapse = ", "))
    if (length(fit$sep.dest))
      notes[[length(notes) + 1L]] <- data.frame(from = af, to = fit$sep.dest, issue = "separation", terms = NA_character_)
    pr <- .aj_cl_predict(fit, Xnew, M, nsteps)       # P x nsteps x M, NA where nobody is at risk
    for (vv in seq_len(nsteps)) {
      ok <- !is.na(pr[1L, vv, 1L])
      if (ok) Tm[, vv, af, ] <- pr[, vv, ]
    }
  }
  out <- array(0, c(P, nsteps, M))
  for (p in seq_len(P)) {
    pv <- numeric(M)
    pv[ji] <- 1
    for (vv in seq_len(nsteps)) {
      pv <- as.numeric(pv %*% Tm[p, vv, , ])
      out[p, vv, ] <- pv
    }
  }
  list(prob = out, separation = sep, notes = do.call(rbind, notes))
}

# internal: fit, for the rows at risk in one from-state af (weights w, next state b, step since the landmark v, covariates X), the multinomial logit
#   P(next = c | step v, Z) = exp(alpha_{c,v} + Z'beta_c) / sum_{c' in O_v} exp(alpha_{c',v} + Z'beta_{c'}),
# where O_v is the set of next states observed at step v (the others have probability 0: the non-parametric baseline puts no mass where there are no events, as the Nelson-Aalen estimator does), alpha_{ref_v, v} = 0 for a reference ref_v (staying in af if observed at step v) and beta_af = 0. Covariate effects beta_c are estimated only for the moves with at least min.events (weighted) events; the others have beta_c = 0 (baseline only), and so do columns of X that are constant among the rows (not estimable). Without covariate effects the MLE is the empirical proportion at every step, i.e. the discrete Aalen-Johansen estimator. Weighted Newton-Raphson with step halving, written as a conditional (choice-set) logit (McFadden, 1974): with D_c the design of the linear predictor of outcome c, the score is sum_c D_c'(w (y_c - p_c)) and the information sum_c D_c' diag(w p_c) D_c - Dbar' diag(w) Dbar, Dbar = sum_c p_c D_c.
.aj_cl_fit <- function(w, b, v, X, af, M, nsteps, min.events, maxit = 50L, tol = 1e-9) {
  obs <- lapply(seq_len(nsteps), \(vv) sort(unique(b[v == vv & w > 0])))
  ref <- vapply(obs, \(o) if (!length(o)) NA_integer_ else if (af %in% o) af else o[1L], integer(1))
  # baseline parameters alpha_{c,v}: observed non-reference outcomes of every step
  apar <- do.call(rbind, lapply(seq_len(nsteps), \(vv) {
    o <- setdiff(obs[[vv]], ref[vv])
    if (length(o)) cbind(c = o, v = vv) else NULL
  }))
  if (is.null(apar)) apar <- matrix(integer(), 0, 2, dimnames = list(NULL, c("c", "v")))
  # covariate effects: moves with enough events, columns that vary among the rows
  ev <- tapply(w, b, sum)
  bmod <- setdiff(as.integer(names(ev)[ev >= min.events]), af)
  # estimable columns of X: those not aliased with the per-step baselines (constant columns, functions of the step only) nor with earlier columns (pivoted QR of the weighted design [step indicators, X])
  xcol <- integer()
  if (ncol(X)) {
    pos <- w > 0
    vs <- sort(unique(v[pos]))
    S <- outer(v[pos], vs, "==") * 1
    q <- qr(cbind(S, X[pos, , drop = FALSE]) * sqrt(w[pos]), tol = 1e-7)
    kept <- q$pivot[seq_len(q$rank)]
    xcol <- sort(kept[kept > length(vs)] - length(vs))
  }
  if (!length(xcol)) bmod <- integer()
  p <- length(xcol)
  na <- nrow(apar)
  J <- na + length(bmod) * p
  n <- length(w)
  Y <- outer(b, seq_len(M), "==") * 1
  avail <- matrix(FALSE, n, M)                       # outcomes in the choice set of each row
  for (vv in seq_len(nsteps)) if (length(obs[[vv]])) avail[v == vv, obs[[vv]]] <- TRUE
  # design of the linear predictor of every outcome c: n x J
  D <- lapply(seq_len(M), function(cc) {
    Dc <- matrix(0, n, J)
    ia <- which(apar[, "c"] == cc)
    for (k in ia) Dc[v == apar[k, "v"], k] <- 1
    ib <- match(cc, bmod)
    if (!is.na(ib)) Dc[, na + (ib - 1L) * p + seq_len(p)] <- X[, xcol, drop = FALSE]
    Dc
  })
  probs <- function(theta) {
    eta <- vapply(seq_len(M), \(cc) as.numeric(D[[cc]] %*% theta), numeric(n))
    eta <- matrix(eta, n, M)
    eta[!avail] <- -Inf
    eta <- eta - apply(eta, 1L, max)
    e <- exp(eta)
    e / rowSums(e)
  }
  ll <- function(Pm) sum(w * rowSums(Y * log(pmax(Pm, 1e-300))))
  # start: empirical log-ratios of every step (the MLE when there are no covariate effects)
  theta <- numeric(J)
  for (k in seq_len(na)) {
    vv <- apar[k, "v"]; cc <- apar[k, "c"]; rr <- ref[vv]
    theta[k] <- log(sum(w[v == vv & b == cc]) / sum(w[v == vv & b == rr]))
  }
  conv <- TRUE
  if (length(bmod)) {
    Pm <- probs(theta)
    cur <- ll(Pm)
    conv <- FALSE
    for (it in seq_len(maxit)) {
      U <- Reduce(`+`, lapply(seq_len(M), \(cc) crossprod(D[[cc]], w * (Y[, cc] - Pm[, cc]))))
      Dbar <- Reduce(`+`, lapply(seq_len(M), \(cc) Pm[, cc] * D[[cc]]))
      I <- Reduce(`+`, lapply(seq_len(M), \(cc) crossprod(D[[cc]], (w * Pm[, cc]) * D[[cc]]))) -
        crossprod(Dbar, w * Dbar)
      step <- tryCatch(solve(I, U), error = function(e) .ginv_sym(I) %*% U)
      s <- 1
      repeat {
        Pn <- probs(theta + s * step)
        new <- ll(Pn)
        if (new >= cur - 1e-10 || s < 1e-6) break
        s <- s / 2
      }
      theta <- theta + s * as.numeric(step)
      Pm <- Pn
      done <- max(abs(s * step)) < tol || abs(new - cur) < tol * (abs(cur) + tol)
      cur <- new
      if (done) { conv <- TRUE; break }
    }
  }
  beta <- matrix(0, M, ncol(X))
  if (length(bmod)) for (ib in seq_along(bmod)) beta[bmod[ib], xcol] <- theta[na + (ib - 1L) * p + seq_len(p)]
  alpha <- matrix(-Inf, nsteps, M)
  for (vv in seq_len(nsteps)) if (!is.na(ref[vv])) alpha[vv, ref[vv]] <- 0
  for (k in seq_len(na)) alpha[apar[k, "v"], apar[k, "c"]] <- theta[k]
  aliased <- setdiff(colnames(X), colnames(X)[xcol])
  big <- if (length(bmod)) bmod[apply(abs(beta[bmod, , drop = FALSE]) > 15, 1L, any)] else integer()
  if (!conv) big <- bmod
  list(alpha = alpha, beta = beta, at.risk = !is.na(ref),
       separation = length(big) > 0, sep.dest = big, aliased = aliased)
}

# internal: predicted one-step probabilities of a fit of .aj_cl_fit() for the profiles of Xnew (P x nsteps x columns: the design of every profile at every step) -> P x nsteps x M array (NA at steps with nobody at risk).
.aj_cl_predict <- function(fit, Xnew, M, nsteps) {
  P <- dim(Xnew)[1L]
  out <- array(NA_real_, c(P, nsteps, M))
  for (vv in which(fit$at.risk)) {
    lin <- if (dim(Xnew)[3L]) matrix(Xnew[, vv, ], P) %*% t(fit$beta) else matrix(0, P, M)    # P x M
    eta <- sweep(lin, 2L, fit$alpha[vv, ], `+`)
    eta[, !is.finite(fit$alpha[vv, ])] <- -Inf
    eta <- eta - apply(eta, 1L, max)
    e <- exp(eta)
    out[, vv, ] <- e / rowSums(e)
  }
  out
}

# internal: discrete-time Aalen-Johansen estimator -> weighted transition counts of every step, turned into empirical one-step matrices (rows with nobody at risk are the identity) and multiplied from a point mass in state ji. Returns an nsteps x M matrix of state occupation probabilities.
.aj_discrete <- function(w, key, M, nsteps, ji) {
  arr <- numeric(M * M * nsteps)
  pos <- w > 0
  if (any(pos)) {
    s <- rowsum(w[pos], key[pos])
    arr[as.integer(rownames(s))] <- s[, 1]
  }
  dim(arr) <- c(M, M, nsteps)
  p <- numeric(M)
  p[ji] <- 1
  out <- matrix(0, nsteps, M)
  for (v in seq_len(nsteps)) {
    Tm <- arr[, , v]
    Ya <- rowSums(Tm)
    ok <- Ya > 0
    Tm[ok, ] <- Tm[ok, , drop = FALSE] / Ya[ok]
    Tm[cbind(which(!ok), which(!ok))] <- 1
    p <- as.numeric(p %*% Tm)
    out[v, ] <- p
  }
  out
}

# Short description: landmarks, history definition, covariates, groups and their sizes.
#' @export
print.LMAJ2 <- function(x, ...) {
  cat(sprintf("<LMAJ2>  landmark Aalen-Johansen estimates from state '%s' at t = %s (%d steps%s)\n",
              x$j, paste(format(x$t), collapse = ", "), x$nsteps,
              if (isTRUE(x$pool) && length(x$t) > 1L) "; landmarks pooled" else ""))
  cat("  history: state at the previous time, X_{t-1} = h\n")
  if (!is.null(x$formula)) {
    cat(sprintf("  covariates: %s (%d profile(s)); effects estimated for moves with >= %s events\n",
                deparse1(x$formula), nrow(x$newdata), format(x$min.events)))
    nt <- x$notes
    if (!is.null(nt)) {
      lab <- paste0(nt$group, ifelse(is.na(nt$landmark), "", paste0("@", nt$landmark)), ", from ", nt$from)
      cst <- nt$issue == "not estimable"
      if (any(cst))
        cat(sprintf("  not estimable (constant in the group, a function of the step only, or collinear; no effect): %s\n",
                    paste0(lab[cst], ": ", nt$terms[cst], collapse = "; ")))
      if (any(!cst))
        cat(sprintf("  separation (unreliable): %s\n", paste0(lab[!cst], " -> ", nt$to[!cst], collapse = "; ")))
    }
  }
  units <- unique(x$prob$landmark)
  for (u in units) {
    sel <- if (is.na(u)) is.na(x$prob$landmark) else !is.na(x$prob$landmark) & x$prob$landmark == u
    g <- unique(x$prob[sel, c("group", "n.subjects")])
    cat(sprintf("  %s: %s\n", if (is.na(u)) "pooled" else paste0("t = ", format(u)),
                paste0(g$group, " (", g$n.subjects, ")", collapse = ", ")))
  }
  cat(sprintf("  %s; differences against '%s'\n",
              if (x$B > 0) sprintf("%d bootstrap replicates, %.0f%% percentile intervals", x$B, 100 * x$conf.level)
              else "no bootstrap", x$baseline))
  invisible(x)
}

#' Plot landmark Aalen-Johansen estimates by history
#'
#' Draws, for one target state, the probability of being in that state after the landmark time for every history group and the first-order estimates, as step functions with their bootstrap intervals (shaded).
#'
#' @param x An "LMAJ2" object.
#' @param state Target state (label).
#' @param groups Groups to draw (default: every history and the two first-order estimates).
#' @param landmark Landmark to draw when there are several and they were not pooled (default: the first).
#' @param profile Covariate profile to draw (a row name of \code{newdata}; default: the first).
#' @param col Colours, one per group.
#' @param ylim,xlab,ylab,main Graphical parameters.
#' @param legend.pos Position of the legend.
#' @param ... Passed to \code{plot()}.
#' @return \code{x}, invisibly.
#' @examples
#' st <- c("A", "B", "C")   # C is absorbing
#' tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
#' tens["A", "A", ] <- 0.7; tens["A", "B", ] <- 0.3
#' tens["B", "B", "A"] <- 0.6; tens["B", "C", "A"] <- 0.4
#' tens["B", "B", "B"] <- 0.3; tens["B", "C", "B"] <- 0.7
#' tens["C", "C", ] <- 1
#' first <- matrix(0, 3, 3, dimnames = list(st, st))
#' first["A", c("A", "B")] <- c(0.7, 0.3)
#' set.seed(1)
#' d <- prep2(simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0)))
#' lm <- LMAJ2(d, j = "B", t = 3, nsteps = 5, B = 50, seed = 1)
#' plot(lm, state = "C")
#' plot(lm, state = "C", groups = c("A", "B"), legend.pos = "bottomright")
#' @export
plot.LMAJ2 <- function(x, state, groups = NULL, landmark = NULL, profile = NULL, col = NULL, ylim = c(0, 1),
                       xlab = NULL, ylab = NULL, main = NULL, legend.pos = "topleft", ...) {
  if (missing(state)) stop("Give the target `state`.", call. = FALSE)
  pr <- x$prob
  pooled <- all(is.na(pr$landmark))
  if (!pooled) {
    if (is.null(landmark)) landmark <- x$t[1L]
    if (!landmark %in% pr$landmark) stop("`landmark` is not one of the landmarks of `x`.", call. = FALSE)
    pr <- pr[pr$landmark == landmark, ]
  }
  if ("profile" %in% names(pr)) {
    if (is.null(profile)) profile <- pr$profile[1L]
    if (!profile %in% pr$profile) stop("`profile` is not one of the profiles of `x`.", call. = FALSE)
    pr <- pr[pr$profile == profile, ]
  }
  t0 <- if (pooled) 0 else landmark
  if (is.null(groups)) groups <- unique(pr$group)
  if (is.null(col)) col <- grDevices::hcl.colors(length(groups), "Dark 3")
  col <- rep(col, length.out = length(groups))
  if (is.null(xlab)) xlab <- if (pooled) "Time since the landmark" else "Time"
  if (is.null(ylab)) ylab <- if (pooled) sprintf("P(%s at landmark + n | %s at landmark, history)", state, x$j)
                             else sprintf("P(X(t) = %s | X(%s) = %s, history)", state, format(landmark), x$j)
  if (is.null(main)) main <- if (pooled) sprintf("Landmarks %s pooled, from %s", paste(format(x$t), collapse = ", "), x$j)
                             else sprintf("Landmark t = %s, from %s", format(landmark), x$j)
  plot(NA, xlim = c(t0, t0 + x$nsteps), ylim = ylim, xlab = xlab, ylab = ylab, main = main, ...)
  for (i in seq_along(groups)) {
    d <- pr[pr$group == groups[i] & pr$state == state, ]
    if (!nrow(d)) next
    tt <- c(t0, t0 + d$step)
    est <- c(as.numeric(state == x$j), d$estimate)
    if (!all(is.na(d$lower))) {
      lo <- c(est[1], d$lower)
      up <- c(est[1], d$upper)
      xs <- c(rep(tt, each = 2)[-1], rev(rep(tt, each = 2)[-1]))
      ys <- c(rep(up, each = 2)[-2 * length(tt)], rev(rep(lo, each = 2)[-2 * length(tt)]))
      rgb <- grDevices::col2rgb(col[i]) / 255
      graphics::polygon(xs, ys, col = grDevices::rgb(rgb[1], rgb[2], rgb[3], 0.15), border = NA)
    }
    graphics::lines(tt, est, type = "s", col = col[i], lwd = 2)
  }
  graphics::legend(legend.pos, legend = groups, col = col, lwd = 2, bty = "n")
  invisible(x)
}
