#' Build second-order counting processes from panel data
#'
#' \code{prep2} takes discrete-time panel data (one row per subject-time with the occupied state) and constructs the second-order counting processes needed to estimate 1-step second-order homogeneous transition probabilities \eqn{P_{hj\ell} = P(X_s = \ell \mid X_{s-1} = j, X_{s-2} = h)}.
#'
#' For each subject the function forms every consecutive triple of observations
#' \eqn{(X_{s-2}, X_{s-1}, X_s) = (h, j, \ell)} and tabulates:
#' \itemize{
#'   \item \eqn{\tilde N_{hj\ell}(s)}: number of subjects observing the path
#'         \eqn{h \to j \to \ell} ending at time \eqn{s};
#'   \item \eqn{\tilde Y_{hj}(s-1)}: number of subjects at risk, i.e. occupying
#'         \eqn{h} at \eqn{s-2} and \eqn{j} at \eqn{s-1}.
#' }
#' These counting processes are indexed by the time \eqn{s \ge 2} of the destination state. The at-risk count is computed as \eqn{\tilde Y_{hj}(s-1) = \sum_\ell \tilde N_{hj\ell}(s)}: with complete follow-up, as in DIVINE, this is exactly the number of subjects in \eqn{h} at \eqn{s-2} and \eqn{j} at \eqn{s-1}; a subject whose follow-up stops in \eqn{j} at \eqn{s-1} (right-censored) is not counted at risk at \eqn{s}, because the next state is not observed.
#'
#' Consecutive \emph{observations} are treated as consecutive time steps.
#'
#' @param data A data frame in long/panel format (one row per subject and time point), e.g. the panel of \code{\link{msprep2}} or the output of \code{\link{simulate2}}, or an \code{"msm2prep"} object from \code{\link{msprep2}} (its panel is used, with its states and absorbing states unless \code{states} or \code{absorbing} are given).
#' @param id,time,state Column names for subject id, discrete time, and state.
#' @param covariates Optional names of baseline (time-fixed) covariate columns to carry into \code{triples}, for \code{\link{P2reg}}. For an \code{"msm2prep"} object the default is its covariates (the columns of its panel other than \code{id}, \code{time} and \code{state}). A covariate that varies within a subject gives a warning and is carried row by row. The names \code{id, time, state, h, j, l, s, d, entered_from} are reserved.
#' @param states Optional state space / ordering. Defaults to sorted observed states.
#' @param absorbing Optional absorbing states; inferred if NULL.
#' @param drop.na If TRUE, drop rows with NA in id/time/state (with a warning) instead of erroring. Default FALSE.
#' @param check.consecutive If TRUE (default), warn when any subject's times are not consecutive integers.
#' @return An object of class "msm2data": a list with the tibbles \code{N} (the counts \eqn{\tilde N_{hj\ell}(s)}, columns \code{h, j, l, s, N}), \code{Y} (the at-risk counts \eqn{\tilde Y_{hj}(s-1)}, columns \code{h, j, s, Y}), \code{triples} (one row per subject per observed triple, columns \code{id, h, j, l, s, d} and the \code{covariates}; used by \code{\link{P2boot}} to resample subjects and by \code{\link{P2reg}}), \code{pairs} (every observed one-step move, including each subject's first move, columns \code{from, to, N}; used by \code{\link{as_tmat}}) and \code{moves} (one row per subject per observed one-step move, columns \code{id, h, j, l, s, d, entered_from} and the \code{covariates}, with \code{h = NA} for a subject's first move; used by \code{\link{markov_test}} and \code{\link{LMAJ2}}), where \code{h, j, l} are factors with levels \code{states}; and \code{states}, \code{absorbing}, \code{covariates}, \code{n} (subjects), \code{ntriples} and \code{time.range}. In \code{triples}, \code{s} is the time of the destination state and \code{d} the number of consecutive time units already spent in the current state \code{j} up to \eqn{s-1} (counted from the start of follow-up), the time scale of a semi-Markov baseline in \code{\link{P2reg}}. In \code{moves}, \code{entered_from} is the state from which the subject entered the current sojourn in \code{j} (the previous \emph{distinct} state), \code{NA} when follow-up started in that sojourn: unlike \code{h} (the state one time unit earlier, equal to \code{j} after the first day in \code{j}) it records how \code{j} was reached.
#' @section Why these counts:
#' The likelihood of a second-order Markov chain depends on the data only through the transition counts \eqn{\tilde N_{hj\ell}} and the at-risk counts \eqn{\tilde Y_{hj}} (Anderson and Goodman, 1957), so they are computed once and every other function reuses them.
#' @references
#' Anderson, T. W. and Goodman, L. A. (1957). Statistical inference about
#' Markov chains. \emph{Annals of Mathematical Statistics}, 28(1), 89-110.
#'
#' Najera-Zuloaga, J., Besalu, M. and Gomez Melis, G. (2025). Second-order
#' Markov multistate models: nonparametric estimation and inference.
#' Manuscript submitted for publication.
#' @examples
#' st <- c("A", "B", "C")   # C is absorbing
#' tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
#' tens["B", "B", "A"] <- 0.6
#' tens["B", "C", "A"] <- 0.4
#' tens["B", "B", "B"] <- 0.3
#' tens["B", "C", "B"] <- 0.7
#' tens["C", "C", ] <- 1
#' first <- matrix(0, 3, 3, dimnames = list(st, st))
#' first["A", "B"] <- 1
#'
#' set.seed(1)
#' panel <- simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0))
#' d <- prep2(panel, id = "id", time = "time", state = "state")
#' d
#' @export
prep2 <- function(data, id = "id", time = "time", state = "state", covariates = NULL, states = NULL, absorbing = NULL, drop.na = FALSE, check.consecutive = TRUE) {

  # Data prepared by msprep2(): use its panel, its covariates, and its state space and absorbing states unless given.
  if (inherits(data, "msm2prep")) {
    if (is.null(states)) states <- data$states
    if (is.null(absorbing)) absorbing <- data$absorbing
    if (is.null(covariates)) covariates <- setdiff(names(data$panel), c("id", "time", "state"))
    data <- data$panel
  }

  # Check the input and keep only the three columns that are needed, renamed to the canonical names id, time and state.

  stopifnot(is.data.frame(data))

  cols <- c(id = id, time = time, state = state)
  missing_cols <- setdiff(c(cols, covariates), names(data))
  if (length(missing_cols))
    stop("Column(s) not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  # The covariates are carried into the triples next to these columns, so they cannot share their names.
  reserved <- intersect(covariates, c("id", "time", "state", "h", "j", "l", "s", "d", "entered_from"))
  if (length(reserved))
    stop("Covariate name(s) reserved by prep2(): ", paste(reserved, collapse = ", "), "; rename them.", call. = FALSE)

  panel <- data |>
    tibble::as_tibble() |>
    dplyr::select(dplyr::all_of(cols), dplyr::all_of(covariates))

  # Missing values. A row with a missing id, time or state cannot be placed in the panel, so it is an error unless drop.na = TRUE, in which case those rows are dropped with a warning.

  bad <- is.na(panel$id) | is.na(panel$time) | is.na(panel$state)

  if (any(bad)) {
    if (!drop.na)
      stop("`id`, `time` and `state` must not contain NA (set drop.na = TRUE to drop these rows).", call. = FALSE)
    warning(sprintf("Dropping %d row(s) with NA in id/time/state.", sum(bad)),
            call. = FALSE)
    panel <- dplyr::filter(panel, !bad)
  }

  # State space. Every later step (the counts, the P2est() tensors, the pair chain of ckequations()) indexes the states by their position in `states`, so it is fixed here: the value given by the user or, by default, the observed states, sorted. Storing the state as a factor with these levels makes an observed state that is not in `states` turn into NA, which is then reported as an error.
  if (is.null(states))
    states <- if (is.factor(panel$state)) levels(droplevels(panel$state))
              else sort(unique(panel$state))
  panel <- dplyr::mutate(panel, state = factor(state, levels = states))
  if (anyNA(panel$state)) stop("Some observed states are not in `states`.", call. = FALSE)

  # Order each subject's observations in time: the triples below are built from consecutive rows.
  n <- dplyr::n_distinct(panel$id)
  panel <- dplyr::arrange(panel, id, time)

  # Regular time grid. Consecutive rows are taken as consecutive time steps, so a subject observed on days 0, 1 and 4 would have days 1 and 4 treated as adjacent. This is a warning rather than an error, because occasional gaps are common in real panels and filling them would mean assuming the unobserved states.

  if (check.consecutive) {
    gaps <- panel |>
      dplyr::summarise(ok = all(diff(time) == 1L), .by = "id")
    if (!all(gaps$ok))
      warning(sprintf(paste("%d subject(s) have non-consecutive time values; triples are formed from consecutive observations."),
                      sum(!gaps$ok)), call. = FALSE)
  }

  # Time already spent in the current state (semi-Markov duration): number the rows within each run of consecutive equal states (1, 2, 3, ...); for the row of time s, the position of the previous row in its run is the number of time units spent in j up to s - 1. A subject whose follow-up starts in j is counted from that first observation.
  # State from which the current run was entered (the previous *distinct* state): the state of the row just before the run starts, NA for the run in which follow-up starts. For the row of time s it is taken from the row of time s - 1, i.e. it describes how the subject reached the current state j.
  panel <- panel |>
    dplyr::mutate(.prev = dplyr::lag(state),
                  .run = cumsum(state != dplyr::lag(state, default = dplyr::first(state))), .by = "id") |>
    dplyr::mutate(.pos = dplyr::row_number(), .entry = dplyr::first(.prev), .by = c("id", ".run")) |>
    dplyr::mutate(d = dplyr::lag(.pos), entered_from = dplyr::lag(.entry), .by = "id") |>
    dplyr::select(-".run", -".pos", -".prev", -".entry")

  # Every observed one-step move X_{s-1} = j -> X_s = l, one row per subject and time, including each subject's first move (which has no previous state, h = NA). h = X_{s-2} is the history of the second-order model; entered_from is the state from which the sojourn in j was entered, the history used by markov_test(history = "entry") and LMAJ2(history = "entry").
  moves <- panel |>
    dplyr::mutate(h = dplyr::lag(state, 2L),
                  j = dplyr::lag(state, 1L), .by = "id") |>
    dplyr::filter(!is.na(j)) |>
    dplyr::select("id", "h", "j", l = "state", s = "time", "d", "entered_from", dplyr::all_of(covariates))

  # Aggregated one-step moves (X_{s-1}, X_s): the first-order transition structure of the data, used by as_tmat().
  pairs <- moves |>
    dplyr::count(from = j, to = l, name = "N")

  # Second-order triples. For every observation X_s = l of a subject, the states two rows and one row earlier are h = X_{s-2} and j = X_{s-1}. The first two observations of each subject have no such history and are dropped.
  trip <- moves |>
    dplyr::filter(!is.na(h)) |>
    dplyr::select("id", "h", "j", "l", "s", "d", dplyr::all_of(covariates))

  if (nrow(trip) == 0L)
    stop("No second-order triples found: each subject needs >= 3 observations.",
         call. = FALSE)

  # Counting processes. N_hjl(s): number of subjects with h -> j -> l at times (s-2, s-1, s). Y_hj(s-1): number of subjects at risk, i.e. with h -> j at (s-2, s-1); computed as the sum of N over l, so that N and Y are aligned at every (h, j, s), which P2est() relies on.
  N <- trip |>
    dplyr::count(h, j, l, s, name = "N")
  Y <- N |>
    dplyr::summarise(Y = sum(N), .by = c("h", "j", "s")) |>
    dplyr::arrange(h, j, s)

  # Absorbing states, if not given: a state that is occupied (appears as j or l) but that nobody is ever seen leaving (it is never the j of a triple with l != j).

  if (is.null(absorbing)) {
    moved <- trip |>
      dplyr::filter(as.integer(j) != as.integer(l)) |>
      dplyr::distinct(j) |>
      dplyr::pull(j)
    occupied <- union(levels(droplevels(trip$j)), levels(droplevels(trip$l)))
    absorbing <- setdiff(occupied, as.character(moved))
  }

  # Baseline covariates are documented as time-fixed: warn if one varies within a subject (usually the wrong column), rather than silently taking one value.
  if (length(covariates)) {
    varying <- panel |>
      dplyr::summarise(dplyr::across(dplyr::all_of(covariates), \(v) dplyr::n_distinct(v, na.rm = TRUE) > 1L), .by = "id") |>
      dplyr::summarise(dplyr::across(dplyr::all_of(covariates), any)) |>
      unlist()
    if (any(varying))
      warning("Covariate(s) not constant within subject, carried row by row: ",
              paste(covariates[varying], collapse = ", "), call. = FALSE)
  }

  # Return the counts together with the information later functions need.
  structure(
    list(N = N, Y = Y, triples = trip, pairs = pairs, moves = moves,
         states = states, absorbing = as.character(absorbing), covariates = covariates,
         n = n, ntriples = nrow(trip), time.range = range(panel$time)),
    class = "msm2data"
  )
}

# Compact summary of an "msm2data" object, shown when it is printed.
#' @export
print.msm2data <- function(x, ...) {
  cat("<msm2data>  second-order counting processes\n")
  cat(sprintf("  subjects        : %d\n", x$n))
  cat(sprintf("  observed triples: %d\n", x$ntriples))
  cat(sprintf("  time range      : %d - %d\n", x$time.range[1], x$time.range[2]))
  cat(sprintf("  states (%d)      : %s\n", length(x$states), paste(x$states, collapse = ", ")))
  cat(sprintf("  absorbing       : %s\n",if (length(x$absorbing)) paste(x$absorbing, collapse = ", ") else "none"))
  cat(sprintf("  distinct (h,j)  : %d\n", nrow(dplyr::distinct(x$Y, h, j))))
  cat(sprintf("  covariates      : %s\n", if (length(x$covariates)) paste(x$covariates, collapse = ", ") else "none"))
  invisible(x)
}

# Exposure of every observed (h, j) pair: the total number of subject-instants at risk (the denominator of the RPE) and the first and last time at which  the pair is observed. Printed and returned invisibly as a tibble.
#' @export
summary.msm2data <- function(object, ...) {
  exposure <- object$Y |>
    dplyr::summarise(total_at_risk = sum(Y), s_min = min(s), s_max = max(s),
                     .by = c("h", "j")) |>
    dplyr::arrange(h, j)
  cat("<msm2data summary>\n")
  cat(sprintf("  %d subjects, %d triples, time %d-%d\n", object$n, object$ntriples, object$time.range[1], object$time.range[2]))
  cat("  exposure per (h, j) pair:\n")
  print(exposure, n = Inf)
  invisible(exposure)
}
