#' Test the first-order Markov assumption, transition by transition
#'
#' For each current state \eqn{j} and destination \eqn{\ell}, tests whether the probability of moving from \eqn{j} to \eqn{\ell} depends on the history of the subject, defined either as the state at the previous time (\code{history = "lag"}, \eqn{h = X_{s-2}}, the history of the second-order model) or as the state from which the current sojourn in \eqn{j} was entered (\code{history = "entry"}, the previous \emph{distinct} state). Under the null hypothesis of first-order Markov behaviour the probability is the same for every history.
#'
#' \code{method = "logrank"} (default) is a log-rank type statistic stratified by time, the discrete-time counterpart of the tests of Titman and Putter (2022), which compare, among the subjects at risk in \eqn{j}, the transitions observed in each history group with those expected from the pooled (history-blind) transition probabilities \emph{at the same time}. With \eqn{n_{g\ell}(s)} the number of subjects of history \eqn{g} who move from \eqn{j} at \eqn{s-1} to \eqn{\ell} at \eqn{s}, \eqn{Y_g(s)} those at risk, \eqn{D_\ell(s) = \sum_g n_{g\ell}(s)} and \eqn{Y(s) = \sum_g Y_g(s)},
#' \deqn{U_{g\ell} = \sum_s \left\{ n_{g\ell}(s) - Y_g(s) \frac{D_\ell(s)}{Y(s)} \right\},}
#' whose covariance is estimated by the sum over \eqn{s} of the (multivariate) hypergeometric covariances of each time-specific table. The statistic \eqn{U^\top V^- U} is the Cochran-Mantel-Haenszel statistic of general association of the history-by-destination tables stratified by time (Mantel and Haenszel, 1959; Landis, Heyman and Koch, 1978); for one destination against the rest (\code{by = "transition"}) it is the \eqn{K}-sample log-rank test of the discrete-time hazard of \eqn{j \to \ell} (Mantel, 1966). It is asymptotically \eqn{\chi^2} with \eqn{\mathrm{rank}(V)} degrees of freedom (\eqn{K - 1}, or \eqn{(K-1)(L-1)} with \code{by = "state"}, when the history groups overlap in time). Because the comparison is made within each time, \strong{the test remains valid when the transition probabilities change with time} (a non-homogeneous first-order chain), which the two tests below do not allow. The price is that only histories observed at the same times are compared: a history that never shares a time with another one carries no information (e.g. when every subject enters \eqn{j} at the same time).
#'
#' \code{method = "lrt"} is the likelihood-ratio statistic of the classical test of Markov order (Anderson and Goodman, 1957), computed from the counts pooled over time: with \eqn{N_h = \sum_s \tilde N_{hj\ell}(s)}, \eqn{Y_h = \sum_s \tilde Y_{hj}(s-1)} and the first-order estimate \eqn{\bar P_{j\ell} = \sum_h N_h / \sum_h Y_h},
#' \deqn{G^2_{j\ell} = 2 \sum_h \left[ N_h \log\frac{N_h}{Y_h \bar P_{j\ell}} + (Y_h - N_h) \log\frac{Y_h - N_h}{Y_h (1 - \bar P_{j\ell})} \right],}
#' asymptotically \eqn{\chi^2_{K-1}}, where \eqn{K} is the number of histories with subjects at risk in \eqn{j} (histories with no move towards \eqn{\ell} count too). With \code{by = "state"} the destinations are tested jointly for each current state,
#' \deqn{G^2_j = 2 \sum_h \sum_\ell N_{h\ell} \log\frac{N_{h\ell}}{Y_h \bar P_{j\ell}},}
#' with \eqn{(K - 1)(L - 1)} degrees of freedom (\eqn{L} = number of observed destinations from \eqn{j}): the Anderson-Goodman test of a first- against a second-order chain, state by state. It assumes a time-homogeneous chain.
#'
#' \code{method = "wald"} is an inverse-variance weighted heterogeneity statistic (Cochran's Q) built on the RPE estimates and their standard errors: with \eqn{w_h = 1/\mathrm{se}_{hj\ell}^2} and \eqn{\bar P_{j\ell} = \sum_h w_h P_{hj\ell} / \sum_h w_h}, \eqn{Q_{j\ell} = \sum_h w_h (P_{hj\ell} - \bar P_{j\ell})^2}, referred to \eqn{\chi^2_{K-1}}, where \eqn{K} is the number of histories with a non-degenerate estimate (se > 0). It is kept for comparison only: histories with an estimate of 0 or 1 (often the most informative ones) are dropped, and with estimated binomial weights the statistic is anti-conservative in moderate samples (in simulations of a first-order chain it rejected about 7\% of the transitions at the 5\% level, and the Holm-adjusted family-wise error rate was about 16\%). Prefer \code{"logrank"} or \code{"lrt"}.
#'
#' All versions rely on the likelihood of the chain factorising over time and history, which makes the contributions of the same subject at different times (or in different histories) asymptotically uncorrelated under the null hypothesis: subjects can contribute to several strata, as in the log-rank test for recurrent risk sets (Andersen et al., 1993).
#'
#' @param object An "msm2data" object from \code{\link{prep2}} (needed for \code{history = "entry"}) or a "P2est" object.
#' @param min.h Minimum number of histories needed to test a transition (or a state). Default 2.
#' @param method \code{"logrank"} (default), \code{"lrt"} or \code{"wald"}; see Details.
#' @param by \code{"transition"} (default): one test per \eqn{(j, \ell)}; \code{"state"}: one joint test per current state \eqn{j} (\code{"logrank"} or \code{"lrt"}).
#' @param p.adjust Method for the multiplicity-adjusted p-values (column \code{p.adj}), passed to \code{\link[stats]{p.adjust}}. Default \code{"holm"}, which controls the family-wise error rate without assuming independent tests; \code{"none"} keeps the unadjusted p-values.
#' @param history \code{"lag"} (default): the history is the state at the previous time, \eqn{X_{s-2}}, as in \code{\link{P2est}}; \code{"entry"}: the state from which the current sojourn in \eqn{j} was entered (subjects whose follow-up started in that sojourn are left out), as in the tests of Titman and Putter (2022) that partition the subjects in \eqn{j} by the state they came from.
#' @return A data frame of class "markov_test", sorted by ascending p-value. With \code{by = "transition"}, one row per tested \eqn{(j, \ell)} (when only two destinations are observed from \eqn{j}, the tests of both are the same test, and only the move out of \eqn{j} is reported) with columns \code{j, l, K, df, statistic, p.value, pooled, p.adj} (\code{pooled} is the history-blind estimate under the null: the first-order RPE for \code{"logrank"} and \code{"lrt"}, inverse-variance weighted for \code{"wald"}). With \code{by = "state"}, one row per current state with columns \code{j, K, L, df, statistic, p.value, p.adj}. Attributes \code{method}, \code{by}, \code{history}, \code{p.adjust}, \code{estimator} and \code{conf.level}.
#' @section Why these tests:
#' The research question is the one of Titman and Putter (2022): among subjects in the same state at the same time, does the way they reached it change what happens next? Their tests compare Nelson-Aalen type estimates of the transition intensities between groups defined by the history, with log-rank statistics; in discrete time the same comparison is the Mantel-Haenszel family of stratified tests, which needs no resampling because every time stratum is a contingency table with a known conditional (hypergeometric) distribution. The likelihood-ratio test is the classical test of the order of a Markov chain observed on many subjects (Anderson and Goodman, 1957; Billingsley, 1961) and is the most powerful when the chain is time-homogeneous. Testing transition by transition is more specific than the global tests of the Markov property (Titman and Putter, 2022; Rodriguez-Girondo and de Una-Alvarez, 2012).
#' @seealso \code{\link{P1est}}, \code{\link{compare_order}}, \code{\link{LMAJ2}}
#' @references
#' Andersen, P. K., Borgan, O., Gill, R. D. and Keiding, N. (1993). \emph{Statistical Models Based on Counting Processes}. Springer.
#'
#' Anderson, T. W. and Goodman, L. A. (1957). Statistical inference about Markov chains. \emph{Annals of Mathematical Statistics}, 28(1), 89-110.
#'
#' Billingsley, P. (1961). Statistical methods in Markov chains. \emph{Annals of Mathematical Statistics}, 32(1), 12-40.
#'
#' Cochran, W. G. (1954). The combination of estimates from different experiments. \emph{Biometrics}, 10(1), 101-129.
#'
#' Holm, S. (1979). A simple sequentially rejective multiple test procedure. \emph{Scandinavian Journal of Statistics}, 6(2), 65-70.
#'
#' Landis, J. R., Heyman, E. R. and Koch, G. G. (1978). Average partial association in three-way contingency tables: a review and discussion of alternative tests. \emph{International Statistical Review}, 46(3), 237-254.
#'
#' Mantel, N. (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. \emph{Cancer Chemotherapy Reports}, 50(3), 163-170.
#'
#' Mantel, N. and Haenszel, W. (1959). Statistical aspects of the analysis of data from retrospective studies of disease. \emph{Journal of the National Cancer Institute}, 22(4), 719-748.
#'
#' Rodriguez-Girondo, M. and de Una-Alvarez, J. (2012). A nonparametric test for Markovianity in the illness-death model. \emph{Statistics in Medicine}, 31(30), 4416-4427.
#'
#' Titman, A. C. and Putter, H. (2022). General tests of the Markov property in multi-state models. \emph{Biostatistics}, 23(2), 380-396.
#' @examples
#' st <- c("A", "B", "C")   # C is absorbing
#' tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
#' tens["A", "A", ] <- 0.7; tens["A", "B", ] <- 0.3          # A -> B at a random time
#' tens["B", "B", "A"] <- 0.6; tens["B", "C", "A"] <- 0.4    # just arrived in B
#' tens["B", "B", "B"] <- 0.3; tens["B", "C", "B"] <- 0.7    # already in B
#' tens["C", "C", ] <- 1
#' first <- matrix(0, 3, 3, dimnames = list(st, st))
#' first["A", c("A", "B")] <- c(0.7, 0.3)
#'
#' set.seed(1)
#' panel <- simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0))
#' d <- prep2(panel)
#' markov_test(d)                                   # log-rank, stratified by time
#' markov_test(d, method = "lrt")                   # likelihood ratio (homogeneous chain)
#' markov_test(d, by = "state")                     # joint test per current state
#' @export
markov_test <- function(object, min.h = 2, method = c("logrank", "lrt", "wald"), by = c("transition", "state"), p.adjust = "holm", history = c("lag", "entry")) {

  # Check the arguments.
  if (!inherits(object, c("msm2data", "P2est")))
    stop("`object` must be an 'msm2data' (prep2()) or a 'P2est' object.", call. = FALSE)
  method <- match.arg(method)
  by <- match.arg(by)
  history <- match.arg(history)
  if (min.h < 2)
    stop("`min.h` must be >= 2: a heterogeneity test needs at least two histories.", call. = FALSE)
  if (by == "state" && method == "wald")
    stop("`by = \"state\"` is only available with `method = \"logrank\"` or `\"lrt\"`.", call. = FALSE)

  # Counts n_{g j l}(s) by history g (column h), current state j, destination l and time s, with the states as text.
  cnt <- .mt_counts(object, history)

  # One test per transition or per current state.
  out <- if (method == "logrank") .mt_logrank(cnt, object$absorbing, min.h, by)
         else {
           est <- .mt_estimates(cnt)
           if (method == "wald") .mt_wald(est, min.h)
           else if (by == "transition") .mt_lrt_transition(est, object$absorbing, min.h)
           else .mt_lrt_state(est, object$absorbing, min.h)
         }

  # With only two destinations from j (typically staying or leaving to l), the tests of j -> j and j -> l are the same test: keep the move out of j only, so that the multiplicity adjustment does not count it twice.
  if (by == "transition" && nrow(out)) {
    two <- cnt |>
      dplyr::filter(!j %in% object$absorbing) |>
      dplyr::distinct(j, l) |>
      dplyr::count(j, name = "n.dest") |>
      dplyr::filter(n.dest == 2L) |>
      dplyr::pull(j)
    out <- out[!(out$j %in% two & (out$l == out$j & out$j %in% out$j[out$l != out$j])), ]
    out <- out[!(out$j %in% two & duplicated(out$j)), ]
  }

  # Nothing testable (e.g. every destination reached from a single history): a well-formed, zero-row result with the documented columns.
  if (!nrow(out)) {
    warning("No transition had >= min.h histories with usable information; nothing to test.", call. = FALSE)
  }

  # Several transitions (or states) are tested at once: adjusted p-values control the family-wise error rate; most significant first.
  out <- out |>
    dplyr::mutate(p.adj = stats::p.adjust(p.value, method = p.adjust)) |>
    dplyr::arrange(p.value)

  structure(as.data.frame(out), class = c("markov_test", "data.frame"),
            method = method, by = by, history = history, p.adjust = p.adjust,
            estimator = if (inherits(object, "P2est")) object$estimator else "RPE",
            conf.level = if (inherits(object, "P2est")) object$conf.level else NA_real_)
}

# internal: counts by history, current state, destination and time -> tibble h, j, l, s, N with the states as text. With history = "lag", h = X_{s-2} (the counting processes of prep2(), also stored in a P2est fit); with history = "entry", h is the state from which the sojourn in j was entered (from the per-subject moves of prep2()).
.mt_counts <- function(object, history) {
  if (history == "lag") {
    N <- object$N
    if (is.null(N))
      stop("`object` has no time-resolved counts; refit it with P2est(prep2(...)) or pass the prep2() object.", call. = FALSE)
    return(N |>
             dplyr::mutate(dplyr::across(c("h", "j", "l"), as.character)) |>
             dplyr::select("h", "j", "l", "s", "N"))
  }
  if (!inherits(object, "msm2data") || is.null(object$moves))
    stop("`history = \"entry\"` needs the prep2() object (with its `moves`).", call. = FALSE)
  object$moves |>
    dplyr::filter(!is.na(entered_from)) |>
    dplyr::count(h = as.character(entered_from), j = as.character(j), l = as.character(l), s, name = "N")
}

# internal: counts pooled over time -> the estimates table of P2est(), one row per observed (h, j, l): p = n.trans / at.risk with its binomial standard error.
.mt_estimates <- function(cnt) {
  at_risk <- dplyr::summarise(cnt, at.risk = sum(N), .by = c("h", "j"))
  cnt |>
    dplyr::summarise(n.trans = sum(N), .by = c("h", "j", "l")) |>
    dplyr::left_join(at_risk, by = c("h", "j")) |>
    dplyr::mutate(p = n.trans / at.risk, se = sqrt(p * (1 - p) / at.risk))
}

# internal: log-rank / Cochran-Mantel-Haenszel, stratified by time -> for every current state j, the history x destination table of every time s; observed minus expected moves, with the hypergeometric covariance of each table, summed over time.
.mt_logrank <- function(cnt, absorbing, min.h, by) {
  cnt <- dplyr::filter(cnt, !j %in% absorbing)
  rows <- list()
  for (jj in sort(unique(cnt$j))) {
    cj <- cnt[cnt$j == jj, ]
    G <- sort(unique(cj$h))
    L <- sort(unique(cj$l))
    S <- sort(unique(cj$s))
    K <- length(G)
    if (K < min.h) next
    # n[g, l, s]: moves of history g to destination l at time s; Yg[g, s]: at risk.
    n <- array(0, c(K, length(L), length(S)))
    n[cbind(match(cj$h, G), match(cj$l, L), match(cj$s, S))] <- cj$N
    Yg <- apply(n, c(1L, 3L), sum)
    Y <- colSums(Yg)
    if (by == "transition") {
      for (li in seq_along(L)) {
        ev <- matrix(n[, li, ], K, length(S))                 # moves to l, history x time
        D <- colSums(ev)
        if (sum(D) == 0 || sum(D) == sum(Y)) next            # pooled 0 or 1: nothing to compare
        U <- rowSums(ev - Yg * rep(D / Y, each = K))
        V <- matrix(0, K, K)
        for (k in which(Y > 1)) {
          f <- D[k] * (Y[k] - D[k]) / (Y[k]^2 * (Y[k] - 1))
          V <- V + f * (diag(Yg[, k], K) * Y[k] - tcrossprod(Yg[, k]))
        }
        q <- .qform(U, V)
        if (q[["df"]] < 1) next
        rows[[length(rows) + 1L]] <- tibble::tibble(
          j = jj, l = L[li], K = K, df = as.integer(q[["df"]]), statistic = q[["stat"]],
          p.value = stats::pchisq(q[["stat"]], q[["df"]], lower.tail = FALSE),
          pooled = sum(D) / sum(Y))
      }
    } else {
      if (length(L) < 2L) next
      U <- numeric(K * length(L))
      V <- matrix(0, K * length(L), K * length(L))
      for (k in seq_along(S)) {
        nk <- matrix(n[, , k], K, length(L))
        Dl <- colSums(nk)
        U <- U + as.vector(t(nk - outer(Yg[, k], Dl) / Y[k]))   # destination varies fastest
        if (Y[k] > 1)
          V <- V + kronecker(diag(Yg[, k], K) * Y[k] - tcrossprod(Yg[, k]),
                             diag(Dl, length(L)) * Y[k] - tcrossprod(Dl)) / (Y[k]^2 * (Y[k] - 1))
      }
      q <- .qform(U, V)
      if (q[["df"]] < 1) next
      rows[[length(rows) + 1L]] <- tibble::tibble(
        j = jj, K = K, L = length(L), df = as.integer(q[["df"]]), statistic = q[["stat"]],
        p.value = stats::pchisq(q[["stat"]], q[["df"]], lower.tail = FALSE))
    }
  }
  if (length(rows)) return(purrr::list_rbind(rows))
  if (by == "transition")
    tibble::tibble(j = character(), l = character(), K = integer(), df = integer(),
                   statistic = numeric(), p.value = numeric(), pooled = numeric())
  else
    tibble::tibble(j = character(), K = integer(), L = integer(), df = integer(),
                   statistic = numeric(), p.value = numeric())
}

# internal: quadratic form U' V^- U with a generalised inverse -> the statistic and the rank of V (its degrees of freedom); directions of V with (numerically) zero variance are dropped.
.qform <- function(U, V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  tol <- max(abs(e$values), 0) * 1e-8
  keep <- e$values > tol & e$values > 0
  if (!any(keep)) return(c(stat = 0, df = 0))
  z <- crossprod(e$vectors[, keep, drop = FALSE], U)
  c(stat = sum(z^2 / e$values[keep]), df = sum(keep))
}

# internal: Wald (Cochran's Q), one test per (j, l) -> weight each history's estimate by its precision, pool them, and measure the weighted squared distance of each history to the pooled estimate. Histories with se = 0 carry no information and are dropped.
.mt_wald <- function(est, min.h) {
  est |>
    dplyr::filter(se > 0) |>
    dplyr::mutate(w = 1 / se^2) |>
    dplyr::summarise(K = dplyr::n(),
                     pooled = sum(w * p) / sum(w),
                     statistic = sum(w * (p - pooled)^2),
                     .by = c("j", "l")) |>
    dplyr::filter(K >= min.h) |>
    dplyr::mutate(df = K - 1L,
                  p.value = stats::pchisq(statistic, df, lower.tail = FALSE)) |>
    dplyr::select("j", "l", "K", "df", "statistic", "p.value", "pooled")
}

# internal: at-risk count of every (h, j) pair, Y_h = sum_s Y_hj(s-1) (repeated on every (h, j, l) row of the estimates). Absorbing current states are left out: nothing can be tested about leaving them.
.mt_risk <- function(est, absorbing) {
  est |>
    dplyr::filter(!j %in% absorbing) |>
    dplyr::distinct(h, j, Yh = at.risk)
}

# internal: x log(x / y), with the convention 0 log 0 = 0.
.xlogx <- function(x, y) ifelse(x > 0, x * log(x / y), 0)

# internal: likelihood ratio, one test per (j, l) -> for every history of j, the moves towards l (0 for a history that never moved there) and the subjects at risk; the first-order estimate pools them.
.mt_lrt_transition <- function(est, absorbing, min.h) {
  risk <- .mt_risk(est, absorbing)
  targets <- est |>
    dplyr::filter(!j %in% absorbing) |>
    dplyr::distinct(j, l)
  risk |>
    dplyr::inner_join(targets, by = "j", relationship = "many-to-many") |>
    dplyr::left_join(dplyr::select(est, "h", "j", "l", Nh = "n.trans"), by = c("h", "j", "l")) |>
    dplyr::mutate(Nh = dplyr::coalesce(as.numeric(Nh), 0)) |>
    dplyr::summarise(K = dplyr::n(),
                     pooled = sum(Nh) / sum(Yh),
                     statistic = 2 * sum(.xlogx(Nh, Yh * pooled) + .xlogx(Yh - Nh, Yh * (1 - pooled))),
                     .by = c("j", "l")) |>
    dplyr::filter(K >= min.h, pooled > 0, pooled < 1) |>       # a pooled 0 or 1 carries no information
    dplyr::mutate(df = K - 1L,
                  p.value = stats::pchisq(statistic, df, lower.tail = FALSE)) |>
    dplyr::select("j", "l", "K", "df", "statistic", "p.value", "pooled")
}

# internal: likelihood ratio, one joint test per current state j -> the K x L table of moves from every history to every destination, against the first-order (pooled) distribution of the next state.
.mt_lrt_state <- function(est, absorbing, min.h) {
  risk <- .mt_risk(est, absorbing)
  at_risk_j <- dplyr::summarise(risk, Yj = sum(Yh), K = dplyr::n(), .by = "j")
  cells <- est |>
    dplyr::filter(!j %in% absorbing) |>
    dplyr::select("h", "j", "l", Nh = "n.trans") |>
    dplyr::left_join(risk, by = c("h", "j")) |>
    dplyr::left_join(at_risk_j, by = "j") |>
    dplyr::mutate(pbar = sum(Nh) / Yj, .by = c("j", "l"))   # first-order estimate of j -> l
  cells |>
    dplyr::summarise(K = dplyr::first(K), L = dplyr::n_distinct(l),
                     statistic = 2 * sum(.xlogx(Nh, Yh * pbar)),
                     .by = "j") |>
    dplyr::filter(K >= min.h, L >= 2L) |>
    dplyr::mutate(df = (K - 1L) * (L - 1L),
                  p.value = stats::pchisq(statistic, df, lower.tail = FALSE)) |>
    dplyr::select("j", "K", "L", "df", "statistic", "p.value")
}

# Printed form of a test: which statistic, which history and which hypothesis, then the table with the numbers rounded (the object keeps full precision).
#' @export
print.markov_test <- function(x, digits = 4, ...) {
  method <- attr(x, "method") %||% "wald"
  by <- attr(x, "by") %||% "transition"
  history <- attr(x, "history") %||% "lag"
  label <- switch(method,
                  logrank = "Log-rank (time-stratified Mantel-Haenszel)",
                  lrt = "Likelihood-ratio (time-homogeneous)",
                  wald = "Wald (Cochran Q)")
  cat(sprintf("<markov_test>  %s test of the first-order Markov assumption\n", label))
  hdesc <- if (history == "lag") "the state at the previous time, X_{s-2} = h"
           else "the state h from which the sojourn in j was entered"
  if (by == "state")
    cat(sprintf("  H0 (per current state j): P(X_s = . | X_{s-1} = j) does not depend on %s\n", hdesc))
  else
    cat(sprintf("  H0 (per transition): P(X_s = l | X_{s-1} = j) does not depend on %s\n", hdesc))
  cat(sprintf("  %d test(s); sorted by ascending p-value\n\n", nrow(x)))
  if (nrow(x)) {
    y <- as.data.frame(x)
    for (nm in intersect(c("statistic", "p.value", "pooled", "p.adj"), names(y)))
      y[[nm]] <- round(y[[nm]], digits)
    print(y, row.names = FALSE)
  }
  invisible(x)
}
