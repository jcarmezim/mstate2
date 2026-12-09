#' Landmark Aalen-Johansen estimates by history, and their difference from the first-order estimate
#'
#' Estimates, non-parametrically and without assuming the Markov property or time homogeneity, the probability of being in each state \eqn{k} at time \eqn{t + n} for the subjects who are in state \eqn{j} at the landmark time \eqn{t}, separately for every history \eqn{h},
#' \deqn{P_{hjk}(t, t+n) = P(X_{t+n} = k \mid X_t = j,\ \mathrm{history} = h), \qquad n = 1, \ldots, nsteps,}
#' together with the two history-blind (first-order) estimates, and the difference between every history and the first-order estimate with a bootstrap confidence interval.
#'
#' The history is the state at the previous time, \eqn{X_{t-1} = h} (\code{history = "lag"}, the history of the second-order model of \code{\link{P2est}}), or the state from which the sojourn in \eqn{j} was entered (\code{history = "entry"}).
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
#' @param object An "msm2data" object from \code{\link{prep2}}.
#' @param j The current state at the landmark time (label or index).
#' @param t The landmark time, on the time scale of the panel (e.g. the day since admission).
#' @param nsteps Number of time units after the landmark (default 9).
#' @param history \code{"lag"} (default) or \code{"entry"}; see Details.
#' @param h Optional histories to keep (labels); by default every observed history with at least \code{min.n} subjects.
#' @param baseline First-order estimate the histories are compared with: \code{"LMAJ"} (default; landmark, valid without the Markov assumption) or \code{"Markov AJ"}.
#' @param B Number of bootstrap replicates (default 200; 0 for point estimates only).
#' @param conf.level Confidence level. Default 0.95.
#' @param min.n Minimum number of subjects of a history at the landmark (default 5).
#' @param seed Optional integer seed for the bootstrap.
#' @return An object of class "LMAJ2", a list with
#'   \code{prob} (tibble: \code{group, n.subjects, step, time, state, estimate, se, lower, upper}),
#'   \code{diff} (tibble: \code{group, baseline, step, time, state, diff, se, lower, upper}; empty without bootstrap),
#'   \code{boot} (array of replicate estimates, groups x steps x states x replicates, or \code{NULL}),
#'   and \code{j, t, nsteps, history, baseline, states, conf.level, B}.
#' @section Why the landmark Aalen-Johansen estimator:
#' The homogeneous second-order model of \code{\link{P2est}} and \code{\link{ckequations}} predicts \eqn{P_{hjk}(t, t+n)} by assuming that the one-step probabilities neither depend on time nor on the history beyond the previous state. The landmark estimator needs neither assumption, so it serves both as the non-parametric estimate the research plan asks for (the landmark Aalen-Johansen estimator by history of Titman and Putter, 2022, and Putter and Spitoni, 2018) and as a check of the model-based predictions: the two should agree when the homogeneous second-order model is right. Its cost is variance: only the subjects in \eqn{j} at \eqn{t} with history \eqn{h} are used.
#' @seealso \code{\link{markov_test}}, \code{\link{ckequations}}, \code{\link{compare_order}}
#' @references
#' Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. \emph{Scandinavian Journal of Statistics}, 5(3), 141-150.
#'
#' Datta, S. and Satten, G. A. (2001). Validity of the Aalen-Johansen estimators of stage occupation probabilities and Nelson-Aalen estimators of integrated transition hazards for non-Markov models. \emph{Statistics & Probability Letters}, 55(4), 403-411.
#'
#' Davison, A. C. and Hinkley, D. V. (1997). \emph{Bootstrap Methods and their Application}. Cambridge University Press.
#'
#' Efron, B. and Tibshirani, R. J. (1993). \emph{An Introduction to the Bootstrap}. Chapman & Hall.
#'
#' Putter, H. and Spitoni, C. (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models: the landmark Aalen-Johansen estimator. \emph{Statistical Methods in Medical Research}, 27(7), 2081-2092.
#'
#' Titman, A. C. and Putter, H. (2022). General tests of the Markov property in multi-state models. \emph{Biostatistics}, 23(2), 380-396.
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
#' @export
LMAJ2 <- function(object, j, t, nsteps = 9L, history = c("lag", "entry"), h = NULL,
                  baseline = c("LMAJ", "Markov AJ"), B = 200, conf.level = 0.95,
                  min.n = 5, seed = NULL) {

  # Check the arguments.
  stopifnot(inherits(object, "msm2data"))
  if (is.null(object$moves))
    stop("`object` has no `moves`; rebuild it with prep2() of this version.", call. = FALSE)
  history <- match.arg(history)
  baseline <- match.arg(baseline)
  .check_conf_level(conf.level)
  if (!is.numeric(t) || length(t) != 1L) stop("`t` must be a single landmark time.", call. = FALSE)
  if (nsteps < 1L) stop("`nsteps` must be >= 1.", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || B < 0) stop("`B` must be a single number >= 0.", call. = FALSE)
  states <- object$states
  M <- length(states)
  ji <- .resolve(j, states)
  if (is.na(ji)) stop("`j` not found in the state space.", call. = FALSE)
  jlab <- states[ji]

  # Landmark population: the subjects in j at t with an observed next state (their move ending at t + 1), and their history.
  mv <- object$moves
  start <- mv[mv$s == t + 1 & as.character(mv$j) == jlab, ]
  if (!nrow(start))
    stop("Nobody is observed in '", jlab, "' at t = ", t, " with a next observation.", call. = FALSE)
  hist <- as.character(if (history == "lag") start$h else start$entered_from)
  hcount <- table(hist[!is.na(hist)])
  hs <- if (is.null(h)) names(hcount)[hcount >= min.n] else intersect(as.character(h), names(hcount))
  if (!length(hs))
    warning("No history has >= min.n subjects at the landmark; only the first-order estimates are returned.", call. = FALSE)

  # The moves of the window (t, t + nsteps] of every subject, coded by step v, from-state a and to-state b; subjects are indexed 1..n for the bootstrap.
  win <- mv[mv$s > t & mv$s <= t + nsteps, ]
  ids <- unique(win$id)
  subj <- match(win$id, ids)
  v <- as.integer(win$s - t)
  a <- match(as.character(win$j), states)
  b <- match(as.character(win$l), states)
  key <- a + (b - 1L) * M + (v - 1L) * M * M          # position in an M x M x nsteps array

  # Group membership of every move: a subject belongs to a landmark group through its history at t.
  lm_hist <- stats::setNames(hist, as.character(start$id))
  in_lm <- as.character(win$id) %in% names(lm_hist)
  hist_row <- unname(lm_hist[as.character(win$id)])
  groups <- c(hs, "LMAJ", "Markov AJ")
  member <- matrix(FALSE, nrow(win), length(groups), dimnames = list(NULL, groups))
  for (g in hs) member[, g] <- in_lm & !is.na(hist_row) & hist_row == g
  member[, "LMAJ"] <- in_lm
  member[, "Markov AJ"] <- TRUE
  nsub <- c(vapply(hs, \(g) sum(hist == g, na.rm = TRUE), numeric(1)),
            LMAJ = nrow(start), `Markov AJ` = length(ids))

  # Aalen-Johansen estimates of every group for one vector of subject weights (1 for the data, the bootstrap counts for a replicate): groups x steps x states.
  estimate_all <- function(wsub) {
    wrow <- wsub[subj]
    out <- array(NA_real_, c(length(groups), nsteps, M))
    for (g in seq_along(groups)) {
      w <- wrow * member[, g]
      if (groups[g] != "Markov AJ" && sum(w[v == 1L]) == 0) next   # nobody of the group in this resample
      out[g, , ] <- .aj_discrete(w, key, M, nsteps, ji)
    }
    out
  }
  est <- estimate_all(rep(1, length(ids)))

  # Subject-level bootstrap: the same resample for every group (paired).
  boot <- NULL
  if (B > 0) {
    if (!is.null(seed)) set.seed(seed)
    nid <- length(ids)
    boot <- vapply(seq_len(B), \(r) estimate_all(tabulate(sample.int(nid, nid, replace = TRUE), nid)),
                   array(0, c(length(groups), nsteps, M)))
    dimnames(boot) <- list(groups, NULL, states, NULL)
  }
  dimnames(est) <- list(groups, NULL, states)

  # Estimates with bootstrap standard errors and percentile intervals.
  alpha <- (1 - conf.level) / 2
  q <- function(x, p) if (all(is.na(x))) NA_real_ else stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  grid <- expand.grid(g = seq_along(groups), n = seq_len(nsteps), k = seq_len(M))
  prob <- tibble::tibble(group = groups[grid$g], n.subjects = unname(nsub[grid$g]),
                         step = grid$n, time = t + grid$n, state = states[grid$k],
                         estimate = est[cbind(grid$g, grid$n, grid$k)])
  if (!is.null(boot)) {
    rep_of <- function(g, n, k) boot[g, n, k, ]
    prob$se <- purrr::pmap_dbl(grid, \(g, n, k) stats::sd(rep_of(g, n, k), na.rm = TRUE))
    prob$lower <- purrr::pmap_dbl(grid, \(g, n, k) q(rep_of(g, n, k), alpha))
    prob$upper <- purrr::pmap_dbl(grid, \(g, n, k) q(rep_of(g, n, k), 1 - alpha))
  } else {
    prob$se <- prob$lower <- prob$upper <- NA_real_
  }
  prob <- dplyr::arrange(prob, factor(group, groups), step, factor(state, states))

  # Difference of every history from the first-order baseline, with the percentile interval of the paired replicate differences.
  diff <- tibble::tibble(group = character(), baseline = character(), step = integer(), time = numeric(),
                         state = character(), diff = numeric(), se = numeric(), lower = numeric(), upper = numeric())
  if (!is.null(boot) && length(hs)) {
    bi <- match(baseline, groups)
    dg <- expand.grid(g = seq_along(hs), n = seq_len(nsteps), k = seq_len(M))
    dd <- function(g, n, k) boot[g, n, k, ] - boot[bi, n, k, ]
    diff <- tibble::tibble(group = hs[dg$g], baseline = baseline, step = dg$n, time = t + dg$n,
                           state = states[dg$k],
                           diff = est[cbind(dg$g, dg$n, dg$k)] - est[cbind(bi, dg$n, dg$k)],
                           se = purrr::pmap_dbl(dg, \(g, n, k) stats::sd(dd(g, n, k), na.rm = TRUE)),
                           lower = purrr::pmap_dbl(dg, \(g, n, k) q(dd(g, n, k), alpha)),
                           upper = purrr::pmap_dbl(dg, \(g, n, k) q(dd(g, n, k), 1 - alpha))) |>
      dplyr::arrange(factor(group, hs), step, factor(state, states))
  }

  structure(list(prob = prob, diff = diff, boot = boot, j = jlab, t = t, nsteps = nsteps,
                 history = history, baseline = baseline, histories = hs, n.subjects = nsub,
                 states = states, conf.level = conf.level, B = B),
            class = "LMAJ2")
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

# Short description: landmark, history definition, groups and their sizes.
#' @export
print.LMAJ2 <- function(x, ...) {
  cat(sprintf("<LMAJ2>  landmark Aalen-Johansen estimates from state '%s' at t = %s (%d steps)\n",
              x$j, format(x$t), x$nsteps))
  cat(sprintf("  history: %s\n", if (x$history == "lag") "state at the previous time (X_{t-1})"
                                 else "state from which the sojourn in j was entered"))
  cat(sprintf("  groups (subjects): %s\n",
              paste0(names(x$n.subjects), " (", x$n.subjects, ")", collapse = ", ")))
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
#' @param col Colours, one per group.
#' @param ylim,xlab,ylab,main Graphical parameters.
#' @param legend.pos Position of the legend.
#' @param ... Passed to \code{plot()}.
#' @return \code{x}, invisibly.
#' @export
plot.LMAJ2 <- function(x, state, groups = NULL, col = NULL, ylim = c(0, 1),
                       xlab = "Time", ylab = NULL, main = NULL, legend.pos = "topleft", ...) {
  if (missing(state)) stop("Give the target `state`.", call. = FALSE)
  if (is.null(groups)) groups <- unique(x$prob$group)
  if (is.null(col)) col <- grDevices::hcl.colors(length(groups), "Dark 3")
  col <- rep(col, length.out = length(groups))
  if (is.null(ylab)) ylab <- sprintf("P(X(t) = %s | X(%s) = %s, history)", state, format(x$t), x$j)
  if (is.null(main)) main <- sprintf("Landmark t = %s, from %s", format(x$t), x$j)
  plot(NA, xlim = c(x$t, x$t + x$nsteps), ylim = ylim, xlab = xlab, ylab = ylab, main = main, ...)
  for (i in seq_along(groups)) {
    d <- x$prob[x$prob$group == groups[i] & x$prob$state == state, ]
    tt <- c(x$t, d$time)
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
