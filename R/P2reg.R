#' Discrete-time cause-specific hazard regression for 1-step second-order
#' transitions
#'
#' Fits the covariate-adjusted discrete-time cause-specific hazard model
#' \deqn{\mathrm{cloglog}(\lambda_{hj\ell}(Z)) = \gamma_{hj\ell} + \beta_{hj\ell}^\top Z}
#' for a fixed history \eqn{(h, j)} (state at the previous and at the current
#' time), one binary GLM per destination \eqn{\ell \neq j}. Here
#' \eqn{\lambda_{hj\ell}(Z) = P(X_s = \ell \mid X_{s-1} = j, X_{s-2} = h, Z)}
#' is the discrete-time cause-specific hazard of moving to \eqn{\ell} (Tutz and
#' Schmid, 2016, ch. 8); the probability of staying in \eqn{j} is
#' \eqn{1 - \sum_{\ell \neq j} \lambda_{hj\ell}}. \code{\link{P2est}} is
#' non-parametric and covariate-free; \code{P2reg} adds covariates and time
#' scales.
#'
#' \strong{Interpretation of \eqn{\exp(\beta)}.} With the (default)
#' complementary log-log link, \eqn{\exp(\beta)} is the ratio of
#' \eqn{-\log(1 - \lambda_{hj\ell})} between two covariate values. For a single
#' type of event this is exactly the hazard ratio of a continuous-time
#' proportional-hazards model observed in grouped time (Prentice and
#' Gloeckler, 1978). With several destinations it approximates the
#' continuous-time cause-specific hazard ratio when the daily probabilities
#' of moving are small, because then \eqn{-\log(1 - \lambda) \approx \lambda}.
#'
#' \strong{Why one binary model per destination.} Each indicator "moves to
#' \eqn{\ell}" is, given the history, a Bernoulli variable with probability
#' \eqn{\lambda_{hj\ell}(Z)}: the marginal of the multinomial transition. The
#' per-destination binomial likelihoods are therefore valid (marginal)
#' likelihoods and give consistent estimators, at the price of some
#' efficiency and of not forcing the fitted probabilities to sum to at most
#' one (a composite-likelihood argument; Varin, Reid and Firth, 2011). A
#' multinomial model would impose that constraint; it is a possible
#' extension. \code{\link{P2reg_all}} obtains staying as one minus the moves.
#'
#' \strong{Standard errors.} Given the second-order model, the days of a
#' patient are conditionally independent and the likelihood factorises, so
#' the model-based GLM standard errors are valid if the model is correct.
#' \code{cluster = TRUE} gives cluster-robust (sandwich) standard errors by
#' patient (Liang and Zeger, 1986; Zeileis, Koll and Graham, 2020), which
#' remain valid if days of the same patient are correlated beyond what the
#' model captures (e.g. unobserved frailty). It is the recommended choice for
#' reporting.
#'
#' The risk set for (h, j) is \code{object$triples} filtered to that pair: one
#' row per subject per at-risk instant, exactly \code{\link{prep2}}'s
#' \eqn{\tilde Y_{hj}(s-1)} at the individual level. All destinations observed
#' from that risk set share it, so a single data preparation step fits every
#' destination-specific model. With \code{formula = ~1} (no covariates), the
#' fitted probability for a given l is, by construction, the sample proportion
#' of the risk set that moved to l -- which is exactly the RPE computed
#' by \code{P2est()}, regardless of the link function
#' used. This identity is a useful internal check that \code{P2reg} and
#' \code{P2est} agree, and is verified in the package's test suite.
#'
#' @param object An "msm2data" object, built with \code{prep2(..., covariates = )}
#'   when the formula uses baseline covariates.
#' @param h,j The preceding and current state defining the risk set (label or index).
#' @param l Optional target state(s) (label or index). If NULL (default), a
#'   separate cause-specific model is fit for every move \eqn{\ell \neq j}
#'   observed from (h, j). \code{l = j} (staying) can be requested
#'   explicitly; its \eqn{\exp(\beta)} is not a hazard ratio.
#' @param formula A one-sided formula giving the covariate predictors, e.g.
#'   \code{~ age + sex}. Default \code{~1} (baseline hazard only, no covariates).
#'   Variables must be \code{covariates} supplied to \code{\link{prep2}}, or
#'   the two time scales stored in \code{object$triples}: \code{s} (time of
#'   the destination) and \code{d} (time already spent in the current state).
#'   They give a flexible baseline: \code{~ age + splines::ns(s, 3)} relaxes
#'   time homogeneity (\eqn{\gamma_{hj\ell}(s)}), \code{~ age + factor(s)}
#'   gives one parameter per time unit, and \code{~ age + log(d)} or
#'   \code{~ age + splines::ns(d, 3)} gives the exploratory semi-Markov
#'   extension \eqn{\gamma_{hj\ell}(d)} (duration dependence). A baseline
#'   that varies with time is the usual discrete-time hazard model (Allison,
#'   1982; Tutz and Schmid, 2016); dependence on the time already spent in the
#'   current state is the semi-Markov ("clock-reset") assumption of multistate
#'   models (Putter, Fiocco and Geskus, 2007).
#' @param family The GLM family/link, as a family object. Default
#'   \code{stats::binomial("cloglog")} (see Details); \code{exp(coef)} is
#'   labelled a hazard ratio only when \code{family$link == "cloglog"}.
#' @param cluster If TRUE, replace the model-based standard errors with a
#'   cluster-robust ("sandwich") estimate clustered by subject id, via
#'   \code{sandwich::vcovCL()} (requires the \pkg{sandwich} package). Relevant
#'   when a subject can contribute more than one at-risk instant to the same
#'   (h, j) risk set. Default FALSE (model-based standard errors).
#' @param model \code{"binary"} (default): one binary model per destination, as
#'   described above (cause-specific hazards). \code{"multinomial"}: a single
#'   baseline-category (multinomial) logit for the next state, with staying in
#'   \eqn{j} as the reference category and one linear predictor per move,
#'   \deqn{P_{hj\ell}(Z) = \frac{\exp(\alpha_{hj\ell} + Z'\beta_{hj\ell})}{1 +
#'   \sum_{k \ne j} \exp(\alpha_{hjk} + Z'\beta_{hjk})},}
#'   so the predicted probabilities of all the moves and of staying are
#'   positive and always sum to one (Agresti, 2013, Ch. 8; Tutz and Schmid,
#'   2016, Ch. 8). \eqn{\exp(\beta)} is then a relative risk ratio: the
#'   multiplicative effect on the odds of moving to \eqn{\ell} rather than
#'   staying. If \code{l} is given, rows moving to other destinations are left
#'   out, so the model is conditional on not moving there. \code{family} is
#'   ignored. The fit is by Newton-Raphson on the exact likelihood (it agrees
#'   with \code{nnet::multinom}), and with \code{formula = ~1} it reproduces
#'   the RPE exactly. With \code{cluster = TRUE} the sandwich covariance is
#'   computed directly (same small-sample factor as
#'   \code{sandwich::vcovCL(type = "HC1")}).
#' @param ... Passed to \code{\link[stats]{glm}} (binary model only).
#' @references
#' Agresti, A. (2013). \emph{Categorical Data Analysis} (3rd ed.). Wiley.
#'
#' Allison, P. D. (1982). Discrete-time methods for the analysis of event
#' histories. \emph{Sociological Methodology}, 13, 61-98.
#'
#' Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
#' generalized linear models. \emph{Biometrika}, 73(1), 13-22.
#'
#' Prentice, R. L. and Gloeckler, L. A. (1978). Regression analysis of grouped
#' survival data with application to breast cancer data. \emph{Biometrics},
#' 34(1), 57-67.
#'
#' Putter, H., Fiocco, M. and Geskus, R. B. (2007). Tutorial in biostatistics:
#' competing risks and multi-state models. \emph{Statistics in Medicine},
#' 26(11), 2389-2430.
#'
#' Tutz, G. and Schmid, M. (2016). \emph{Modeling Discrete Time-to-Event Data}.
#' Springer.
#'
#' Varin, C., Reid, N. and Firth, D. (2011). An overview of composite
#' likelihood methods. \emph{Statistica Sinica}, 21(1), 5-42.
#'
#' Zeileis, A., Koll, S. and Graham, N. (2020). Various versatile variances:
#' an object-oriented implementation of clustered covariances in R.
#' \emph{Journal of Statistical Software}, 95(1), 1-36.
#' @return An object of class "P2reg": a list with \code{models} (one
#'   \code{stats::glm} fit per destination state, named by state; \code{NULL}
#'   for the multinomial model, stored in \code{multinom} instead),
#'   \code{model}, \code{h},
#'   \code{j}, \code{states}, \code{formula}, \code{family}, \code{cluster},
#'   \code{n} (subjects at risk) and \code{n.risk} (at-risk instants).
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
#'
#' # attach a synthetic, subject-level covariate (plays no role in the
#' # simulation, so its estimated effect should be negligible)
#' ids <- unique(panel$id)
#' set.seed(2)
#' panel$age <- stats::setNames(sample(40:80, length(ids), TRUE),
#'                              ids)[as.character(panel$id)]
#'
#' d2  <- prep2(panel, covariates = "age", states = st)
#' reg <- P2reg(d2, h = "A", j = "B", formula = ~age)
#' summary(reg)
#' @export
P2reg <- function(object, h, j, l = NULL, formula = ~1,
                  family = stats::binomial("cloglog"), cluster = FALSE,
                  model = c("binary", "multinomial"), ...) {

  # Check the arguments.
  stopifnot(inherits(object, "msm2data"))
  model <- match.arg(model)
  if (cluster && !requireNamespace("sandwich", quietly = TRUE))
    stop("Package 'sandwich' is required for cluster = TRUE.", call. = FALSE)
  states <- object$states
  hi <- .resolve(h, states)
  ji <- .resolve(j, states)
  if (anyNA(c(hi, ji))) stop("`h` or `j` not found in the state space.", call. = FALSE)
  hlab <- states[hi]
  jlab <- states[ji]

  # The risk set of (h, j): one row per subject and instant in j after h, i.e. prep2()'s Y_hj(s-1) at the individual level, with the covariates of each row.
  risk <- object$triples |>
    dplyr::filter(as.character(h) == hlab, as.character(j) == jlab)
  if (!nrow(risk))
    stop("No observed (h, j) = (", hlab, ", ", jlab, ") triples in `object`.", call. = FALSE)

  # Destinations: by default the moves l != j observed from the risk set (a hazard is the probability of leaving towards l; staying is its complement). Staying can be requested with l = j.
  targets <- if (is.null(l)) setdiff(sort(unique(as.character(risk$l))), jlab) else {
    li <- .resolve(l, states)
    if (anyNA(li)) stop("`l` not found in the state space.", call. = FALSE)
    states[li]
  }
  if (!length(targets))
    stop("No move out of '", jlab, "' is observed from (h, j) = (", hlab, ", ", jlab,
         "); request destinations explicitly with `l`.", call. = FALSE)

  # The formula: one-sided (the response is built internally for each l), with baseline covariates and the time scales s (time of the destination) and d (time already spent in j).
  if (length(formula) != 2L)
    stop("`formula` must be one-sided (e.g. ~ age + sex): the response is the indicator of moving to each destination, built internally.", call. = FALSE)
  rhs <- formula[[length(formula)]]
  miss <- setdiff(all.vars(rhs), c(object$covariates, "s", "d"))
  if (length(miss))
    stop(if (!length(object$covariates)) "`object` carries no covariates; build it with prep2(..., covariates = ). " else "",
         "`formula` uses variable(s) that are not covariates of `object` (or s, d): ",
         paste(miss, collapse = ", "), call. = FALSE)

  # Multinomial: one baseline-category logit for staying (reference) and the moves jointly, so the predicted probabilities of the moves always sum to less than one.
  if (model == "multinomial") {
    targets <- setdiff(targets, jlab)
    if (!length(targets))
      stop("With model = \"multinomial\", `l` must include at least one destination other than j.", call. = FALSE)
    mn <- .p2reg_multinom(risk, rhs, formula, jlab, targets, cluster, hlab)
    return(structure(list(models = NULL, multinom = mn, model = "multinomial",
                          targets = targets, h = hlab, j = jlab, states = states,
                          formula = formula, family = NULL, cluster = cluster,
                          n = dplyr::n_distinct(risk$id), n.risk = nrow(risk)),
                     class = "P2reg"))
  }

  # One binary GLM per destination: the response is 1 for the rows that moved to l and 0 for all the others in the same risk set (staying or moving elsewhere), the usual cause-specific hazard construction. The formula is evaluated in its own environment, so that functions such as splines::ns() are found. With cluster = TRUE, the cluster-robust covariance by subject is stored with the fit.
  fm <- stats::as.formula(paste0(".y ~ ", deparse1(rhs)), env = environment(formula))
  fit_one <- function(tgt) {
    dat <- dplyr::mutate(risk, .y = as.integer(as.character(l) == tgt))
    fit <- tryCatch(stats::glm(fm, data = dat, family = family, ...),
                    error = function(e) {
                      # a categorical covariate with a single level in this risk set cannot be estimated: say so clearly
                      if (grepl("contrasts can be applied only to factors", conditionMessage(e)))
                        stop("A categorical covariate takes a single value in the risk set of (h, j) = (", hlab, ", ", jlab,
                             "), so its effect cannot be estimated there.", call. = FALSE)
                      stop(e)
                    })
    if (cluster) fit$P2reg.vcov <- sandwich::vcovCL(fit, cluster = dat$id)
    fit
  }
  fits <- stats::setNames(purrr::map(targets, fit_one), targets)

  structure(list(models = fits, model = "binary", h = hlab, j = jlab, states = states,
                 formula = formula, family = family, cluster = cluster,
                 n = dplyr::n_distinct(risk$id), n.risk = nrow(risk)),
            class = "P2reg")
}

#' Predict covariate-adjusted 1-step second-order transition probabilities
#'
#' @param object A "P2reg" object.
#' @param newdata A data frame with one row per covariate profile, columns
#'   matching the variables in \code{object$formula}.
#' @param type Passed to \code{stats::predict.glm}; \code{"response"} (default)
#'   gives probabilities.
#' @param ... Passed to \code{stats::predict.glm}.
#' @return A numeric matrix, one row per row of \code{newdata} and one column
#'   per destination state (named), giving \eqn{P_{hj\ell}(Z)} for each l.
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
#' ids <- unique(panel$id)
#' set.seed(2)
#' panel$age <- stats::setNames(sample(40:80, length(ids), TRUE),
#'                              ids)[as.character(panel$id)]
#'
#' d2  <- prep2(panel, covariates = "age", states = st)
#' reg <- P2reg(d2, h = "A", j = "B", formula = ~age)
#' predict(reg, newdata = data.frame(age = c(40, 60, 80)))
#' @export
predict.P2reg <- function(object, newdata, type = "response", ...) {

  # Multinomial: the probabilities of the modelled moves (staying is the remainder); a requested destination never observed from (h, j) has probability 0.
  if (identical(object$model, "multinomial")) {
    P <- .mn_predict(object$multinom, newdata)
    out <- matrix(0, nrow(newdata), length(object$targets),
                  dimnames = list(rownames(newdata), object$targets))
    obs <- intersect(object$targets, colnames(P))
    out[, obs] <- P[, obs]
    return(out)
  }

  # One column per destination model, evaluated on the same newdata (vapply and matrix() keep the destination names even with one row).
  out <- vapply(object$models, \(fit) unname(stats::predict(fit, newdata = newdata, type = type, ...)),
                numeric(nrow(newdata)))
  matrix(out, nrow = nrow(newdata),
         dimnames = list(rownames(newdata), names(object$models)))
}

# Short description of a fit: risk set, destinations, subjects and instants, covariates and type of standard errors.
#' @export
print.P2reg <- function(x, ...) {
  if (identical(x$model, "multinomial")) {
    m <- x$multinom
    cat(sprintf("<P2reg>  multinomial logit model from (h, j) = (%s, %s)\n", x$h, x$j))
    cat(sprintf("  outcomes: %s (reference) vs %s\n", m$levels[1L], paste(m$levels[-1L], collapse = ", ")))
    cat(sprintf("  %d subject(s), %d at-risk instant(s)%s\n", x$n, x$n.risk,
                if (m$n.excluded > 0) sprintf(" (%d moving to other destinations excluded)", m$n.excluded) else ""))
    cat(sprintf("  covariates   : %s\n", deparse1(x$formula[[length(x$formula)]])))
    if (length(m$aliased)) cat(sprintf("  not estimable: %s\n", paste(m$aliased, collapse = ", ")))
    cat(sprintf("  std. errors  : %s\n", if (x$cluster) "cluster-robust (subject id)" else "model-based"))
    return(invisible(x))
  }
  cat(sprintf("<P2reg>  %d destination-specific %s hazard model(s) from (h, j) = (%s, %s)\n",
              length(x$models), x$family$link, x$h, x$j))
  cat(sprintf("  destinations: %s\n", paste(names(x$models), collapse = ", ")))
  cat(sprintf("  %d subject(s), %d at-risk instant(s)\n", x$n, x$n.risk))
  cat(sprintf("  covariates   : %s\n", deparse1(x$formula[[length(x$formula)]])))
  cat(sprintf("  std. errors  : %s\n", if (x$cluster) "cluster-robust (subject id)" else "model-based"))
  invisible(x)
}

# Coefficient table of every destination model: estimate, standard error (cluster-robust if requested), exponentiated coefficient with its Wald interval and p-value. exp(coef) is labelled a hazard ratio only under the cloglog link.
#' @export
summary.P2reg <- function(object, conf.level = 0.95, ...) {
  .check_conf_level(conf.level)
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  hr_ok <- identical(object$family$link, "cloglog")

  # Multinomial: one block of coefficients per move, contrasted with staying; exp(coef) is a relative risk ratio (the odds of moving to l rather than staying).
  if (identical(object$model, "multinomial")) {
    m <- object$multinom
    b <- as.vector(t(m$coef))
    se <- sqrt(pmax(diag(m$vcov), 0))
    out <- data.frame(l = rep(rownames(m$coef), each = ncol(m$coef)),
                      term = rep(colnames(m$coef), nrow(m$coef)),
                      estimate = b, se = se) |>
      dplyr::mutate(RRR = exp(estimate),
                    RRR.lower = exp(estimate - z * se),
                    RRR.upper = exp(estimate + z * se),
                    p.value = 2 * stats::pnorm(-abs(estimate / se)))
    return(structure(out, class = c("summary.P2reg", "data.frame"),
                     h = object$h, j = object$j, cluster = object$cluster,
                     link = "mlogit", reference = m$levels[1L], conf.level = conf.level))
  }

  one_model <- function(fit, tgt) {
    V <- if (!is.null(fit$P2reg.vcov)) fit$P2reg.vcov else stats::vcov(fit)
    b <- stats::coef(fit)
    se <- sqrt(diag(V))[names(b)]   # terms not estimable (NA coefficient) have no variance: NA
    tibble::tibble(l = tgt, term = names(b), estimate = unname(b), se = unname(se)) |>
      dplyr::mutate(exp.coef = exp(estimate),
                    exp.lower = exp(estimate - z * se),
                    exp.upper = exp(estimate + z * se),
                    p.value = 2 * stats::pnorm(-abs(estimate / se)))
  }
  out <- purrr::imap(object$models, one_model) |>
    purrr::list_rbind() |>
    as.data.frame()
  if (hr_ok) names(out)[names(out) %in% c("exp.coef", "exp.lower", "exp.upper")] <- c("HR", "HR.lower", "HR.upper")

  structure(out, class = c("summary.P2reg", "data.frame"),
            h = object$h, j = object$j, cluster = object$cluster,
            link = object$family$link, conf.level = conf.level)
}

# Printed summary: risk set, link and type of standard errors, then the rounded table.
#' @export
print.summary.P2reg <- function(x, digits = 4, ...) {
  cat(sprintf("<P2reg>  %s, (h, j) = (%s, %s)\n",
              if (identical(attr(x, "link"), "mlogit")) "multinomial logit regression of the next state"
              else "discrete-time cause-specific hazard regression",
              attr(x, "h"), attr(x, "j")))
  if (identical(attr(x, "link"), "mlogit"))
    cat(sprintf("  multinomial logit, reference = staying in %s (exp(coef) is a relative risk ratio, RRR)\n",
                attr(x, "reference")))
  else
    cat(sprintf("  link: %s%s\n", attr(x, "link"),
                if (attr(x, "link") == "cloglog") " (exp(coef) is a hazard ratio)" else ""))
  cat(sprintf("  %.0f%% CIs; %s standard errors\n", 100 * attr(x, "conf.level"),
              if (isTRUE(attr(x, "cluster"))) "cluster-robust (subject id)" else "model-based"))
  y <- x
  for (nm in intersect(names(y), c("estimate", "se", "HR", "HR.lower", "HR.upper", "RRR", "RRR.lower", "RRR.upper",
                                   "exp.coef", "exp.lower", "exp.upper", "p.value")))
    y[[nm]] <- round(y[[nm]], digits)
  print(as.data.frame(y), row.names = FALSE)
  invisible(x)
}

# Subsetting keeps the header attributes, so that e.g. summary(fit)[summary(fit)$term != "(Intercept)", ] still prints correctly.
#' @export
`[.summary.P2reg` <- function(x, ...) {
  out <- NextMethod()
  if (is.data.frame(out)) {
    for (a in c("h", "j", "cluster", "link", "reference", "conf.level")) attr(out, a) <- attr(x, a)
    class(out) <- class(x)
  }
  out
}

#' Forest plot of the effects estimated by P2reg()
#'
#' Draws, for every destination and covariate term, the exponentiated
#' coefficient (a hazard ratio under the cloglog link) with its confidence
#' interval, on a log scale with a reference line at 1. Intercepts are
#' omitted.
#'
#' @param x A "P2reg" object.
#' @param conf.level Confidence level of the intervals. Default 0.95.
#' @param terms Optional character vector of terms to show (default: all
#'   non-intercept terms).
#' @param col Colour of points and intervals.
#' @param xlab,main Axis label and title.
#' @param ... Passed to \code{plot()}.
#' @return The \code{summary()} table of the plotted terms, invisibly.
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
#' set.seed(1)
#' panel <- simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0))
#' ids <- unique(panel$id)
#' panel$age <- stats::setNames(sample(40:80, length(ids), TRUE), ids)[as.character(panel$id)]
#' reg <- P2reg(prep2(panel, covariates = "age", states = st), h = "B", j = "B",
#'              formula = ~ age + log(d))
#' plot(reg)
#' @export
plot.P2reg <- function(x, conf.level = 0.95, terms = NULL, col = "#1E2761",
                       xlab = NULL, main = NULL, ...) {

  # The non-intercept terms to draw, with their exponentiated estimates and intervals.
  sm <- summary(x, conf.level = conf.level)
  sm <- sm[sm$term != "(Intercept)", , drop = FALSE]
  if (!is.null(terms)) sm <- sm[sm$term %in% terms, , drop = FALSE]
  if (!nrow(sm)) stop("No covariate terms to plot.", call. = FALSE)
  hr <- identical(attr(sm, "link"), "cloglog")
  rrr <- identical(attr(sm, "link"), "mlogit")
  est <- if (hr) sm$HR else if (rrr) sm$RRR else sm$exp.coef
  lo  <- if (hr) sm$HR.lower else if (rrr) sm$RRR.lower else sm$exp.lower
  up  <- if (hr) sm$HR.upper else if (rrr) sm$RRR.upper else sm$exp.upper
  k <- nrow(sm)
  y <- rev(seq_len(k))

  # Points and intervals on a log scale, with a reference line at 1 and one labelled row per destination and term.
  if (is.null(xlab)) xlab <- if (hr) "Hazard ratio (log scale)" else if (rrr) "Relative risk ratio vs staying (log scale)" else "exp(coef) (log scale)"
  if (is.null(main)) main <- sprintf("(h, j) = (%s, %s)", x$h, x$j)
  op <- graphics::par(mar = c(4.5, max(8, max(nchar(paste(sm$l, sm$term))) * 0.55), 2.5, 1))
  on.exit(graphics::par(op))
  plot(est, y, log = "x", xlim = range(c(lo, up, 1), finite = TRUE), ylim = c(0.5, k + 0.5),
       yaxt = "n", ylab = "", xlab = xlab, main = main, pch = 15, col = col, ...)
  graphics::segments(lo, y, up, y, col = col, lwd = 2)
  graphics::abline(v = 1, lty = 2, col = "grey50")
  graphics::axis(2, at = y, labels = paste0(sm$l, ": ", sm$term), las = 1, cex.axis = 0.8)
  invisible(sm)
}

#' Covariate-adjusted second-order model for every history
#'
#' Fits \code{\link{P2reg}} for \strong{every} observed history \eqn{(h, j)}
#' (with \eqn{j} transient), modelling the moves \eqn{j \to \ell}, \eqn{\ell \ne j};
#' staying in \eqn{j} is obtained by difference. The \code{predict()} method
#' then assembles, for any covariate profile, the full covariate-adjusted
#' tensor \eqn{\hat P_{hj\ell}(Z)}, which \code{\link{ckequations}},
#' \code{\link{probtrans2}}-style propagation or \code{\link{simulate2}} accept
#' directly: this gives covariate-adjusted \eqn{n}-step predictions through
#' the extended Chapman-Kolmogorov relation.
#'
#' The tensor is time-homogeneous when the formula uses only baseline
#' covariates. If it uses \code{s} or \code{d}, \code{predict()} needs their
#' values in \code{newdata} and returns the one-step tensor at those values;
#' propagating it with \code{ckequations()} then assumes those values stay
#' fixed, which is only an approximation.
#'
#' @inheritParams P2reg
#' @param min.events Minimum number of observed moves from a history to a
#'   destination for that destination model to be fitted. Destinations below it
#'   keep their non-parametric RPE probability (as in \code{\link{P2est}}),
#'   and a history with no destination above it keeps its whole RPE row.
#'   Default 5.
#' @return An object of class "P2reg_all": a list with \code{fits} (one
#'   \code{P2reg} per fitted history, named \code{"h|j"}), \code{rpe} (the
#'   \code{P2est} fit used for the rows that are not modelled), \code{pairs}
#'   (data frame of histories, whether each was modelled, which terms were
#'   not estimable in it or why it was not modelled, and \code{kept_rpe}, the
#'   destinations with fewer than \code{min.events} moves kept at the RPE), \code{formula},
#'   \code{family} (\code{NULL} for the multinomial model), \code{model},
#'   \code{states}, \code{absorbing}.
#' @section Why this construction:
#' Each move is modelled as in \code{\link{P2reg}} and staying in \eqn{j} is
#' obtained as one minus the moves, so every row of the predicted tensor is a
#' probability distribution and the tensor can be propagated by
#' \code{\link{ckequations}}, which gives covariate-adjusted predictions with
#' the same machinery as \code{\link{P2est}}. Destinations with fewer than
#' \code{min.events} moves from a history keep the non-parametric estimate: a
#' regression there would rest on too few events and may not even have a finite
#' maximum likelihood estimate (complete separation; Albert and Anderson,
#' 1984) (the usual guidance asks for roughly 5 to
#' 10 events per parameter; Vittinghoff and McCulloch, 2007). If the predicted
#' moves add up to more than one (possible because the per-destination models
#' are fitted separately), they are rescaled with a warning. With
#' \code{model = "multinomial"} this cannot happen: the moves of each history
#' are modelled jointly by a multinomial logit (see \code{\link{P2reg}}),
#' conditional on not moving to the destinations kept at the RPE, and the
#' predicted moves are multiplied by the probability of not going there; with
#' \code{formula = ~1} the predicted tensor is then exactly the RPE.
#'
#' @references
#' Agresti, A. (2013). \emph{Categorical Data Analysis} (3rd ed.). Wiley.
#'
#' Albert, A. and Anderson, J. A. (1984). On the existence of maximum
#' likelihood estimates in logistic regression models. \emph{Biometrika},
#' 71(1), 1-10.
#'
#' Vittinghoff, E. and McCulloch, C. E. (2007). Relaxing the rule of ten events
#' per variable in logistic and Cox regression. \emph{American Journal of
#' Epidemiology}, 165(6), 710-718.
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
#' set.seed(1)
#' panel <- simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0))
#' ids <- unique(panel$id)
#' panel$age <- stats::setNames(sample(40:80, length(ids), TRUE), ids)[as.character(panel$id)]
#' all_fit <- P2reg_all(prep2(panel, covariates = "age", states = st), formula = ~ age)
#' P70 <- predict(all_fit, newdata = data.frame(age = 70))   # tensor for a 70-year-old
#' ckequations(P70, h = "A", j = "B", l = "C", nsteps = 4)
#' @export
P2reg_all <- function(object, formula = ~1, family = stats::binomial("cloglog"),
                      cluster = FALSE, min.events = 5,
                      model = c("binary", "multinomial"), ...) {
  model <- match.arg(model)

  # The non-parametric fit (kept for the histories that are not modelled) and the histories (h, j) with j transient.
  stopifnot(inherits(object, "msm2data"))
  rpe <- P2est(object)
  histories <- object$Y |>
    dplyr::distinct(h = as.character(h), j = as.character(j)) |>
    dplyr::filter(!j %in% object$absorbing)

  # Moves out of j observed in each history, destination by destination. A destination model is fitted only if that destination has at least min.events moves: with fewer events the binary model is unstable or not estimable at all (separation; Albert and Anderson, 1984), and its row keeps the RPE of that destination.
  moves <- object$triples |>
    dplyr::filter(as.character(l) != as.character(j)) |>
    dplyr::count(h = as.character(h), j = as.character(j), l = as.character(l), name = "n.l") |>
    dplyr::summarise(n.moves = sum(n.l),
                     dest = list(sort(l[n.l >= min.events])),
                     kept = list(sort(l[n.l < min.events])),
                     .by = c("h", "j"))
  histories <- histories |>
    dplyr::left_join(moves, by = c("h", "j")) |>
    dplyr::mutate(n.moves = dplyr::coalesce(n.moves, 0L),
                  modelled = lengths(dest) > 0)

  # P2reg() for every history with enough moves; terms that cannot be estimated in a history (glm() returns NA, typically a covariate constant in its risk set) are recorded.
  # A history where the model cannot be fitted at all (a categorical covariate with a single level in its risk set) keeps the RPE, and the reason is recorded.
  fit_one <- function(hh, jj, dest) {
    tryCatch(P2reg(object, h = hh, j = jj, l = dest, formula = formula, family = family,
                   cluster = cluster, model = model, ...),
             error = function(e) if (grepl("single value", conditionMessage(e))) NULL else stop(e))
  }
  modelled <- dplyr::filter(histories, modelled)
  fits <- stats::setNames(purrr::pmap(list(modelled$h, modelled$j, modelled$dest), fit_one),
                          paste(modelled$h, modelled$j, sep = "|"))
  failed <- names(fits)[purrr::map_lgl(fits, is.null)]
  fits <- purrr::compact(fits)
  aliased <- purrr::map_chr(fits, \(fit) {
    na_terms <- if (identical(fit$model, "multinomial")) fit$multinom$aliased else
      unique(unlist(purrr::map(fit$models, \(m) names(which(is.na(stats::coef(m)))))))
    paste(na_terms, collapse = ", ")
  })
  pairs <- histories |>
    dplyr::mutate(key = paste(h, j, sep = "|"),
                  modelled = modelled & !key %in% failed,
                  aliased = dplyr::coalesce(aliased[key], ""),
                  aliased = dplyr::if_else(key %in% failed, "a categorical covariate with a single level (kept at the RPE)", aliased)) |>
    dplyr::mutate(kept_rpe = purrr::map_chr(kept, \(k) if (is.null(k)) "" else paste(k, collapse = ", "))) |>
    dplyr::select("h", "j", "modelled", "aliased", "kept_rpe") |>
    as.data.frame()

  structure(list(fits = fits, rpe = rpe, pairs = pairs, formula = formula,
                 family = if (model == "binary") family, model = model,
                 states = object$states, absorbing = object$absorbing),
            class = "P2reg_all")
}

# Short description: link, covariates, histories modelled and terms that could not be estimated.
#' @export
print.P2reg_all <- function(x, ...) {
  cat(sprintf("<P2reg_all>  covariate-adjusted second-order model (%s)\n",
              if (identical(x$model, "multinomial")) "multinomial logit" else paste(x$family$link, "link")))
  cat(sprintf("  covariates  : %s\n", deparse1(x$formula[[length(x$formula)]])))
  cat(sprintf("  histories   : %d modelled, %d kept at the RPE\n",
              sum(x$pairs$modelled), sum(!x$pairs$modelled)))
  al <- x$pairs[x$pairs$modelled & nzchar(x$pairs$aliased), , drop = FALSE]
  if (nrow(al))
    cat(sprintf("  not estimable (constant in the risk set; set to 0 in predictions): %s\n",
                paste0("(", al$h, ", ", al$j, ") ", al$aliased, collapse = "; ")))
  kept <- x$pairs[!x$pairs$modelled & nzchar(x$pairs$aliased), , drop = FALSE]
  if (nrow(kept))
    cat(sprintf("  not modelled: %s\n", paste0("(", kept$h, ", ", kept$j, ") ", kept$aliased, collapse = "; ")))
  few <- x$pairs[x$pairs$modelled & nzchar(x$pairs$kept_rpe %||% ""), , drop = FALSE]
  if (nrow(few))
    cat(sprintf("  destinations kept at the RPE (< min.events moves): %s\n",
                paste0("(", few$h, ", ", few$j, ") -> ", few$kept_rpe, collapse = "; ")))
  invisible(x)
}

# Coefficient tables of every modelled history, stacked with their (h, j).
#' @export
summary.P2reg_all <- function(object, conf.level = 0.95, ...) {
  purrr::map(object$fits, \(fit)
    tibble::tibble(h = fit$h, j = fit$j, as.data.frame(summary(fit, conf.level = conf.level)))) |>
    purrr::list_rbind() |>
    as.data.frame()
}

#' Covariate-adjusted second-order tensor for given covariate profiles
#'
#' @param object A "P2reg_all" object.
#' @param newdata Data frame of covariate profiles (one row per profile), with
#'   the variables used in the formula.
#' @param ... Unused.
#' @return For a single-row \code{newdata}, an \eqn{M \times M \times M} tensor
#'   in \code{P[j, l, h]} layout; otherwise a list of such tensors, one per row.
#'   For every modelled history the predicted move probabilities are taken
#'   from the fitted models and the probability of staying is one minus their
#'   sum (with binary models, if the predicted moves sum to more than 1, they
#'   are rescaled to 1 and a warning is given; the multinomial model never
#'   needs it). Non-modelled histories keep their RPE row, and
#'   absorbing states keep probability 1.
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
#' panel <- simulate2(500, tens, first, init = c(A = 1, B = 0, C = 0))
#' panel$age <- stats::rnorm(500, 60, 10)[panel$id]
#' fit <- P2reg_all(prep2(panel, covariates = "age", states = st), formula = ~ age)
#' P60 <- predict(fit, newdata = data.frame(age = 60))           # one tensor
#' Pl <- predict(fit, newdata = data.frame(age = c(50, 70)))     # a list of two
#' ckequations(P60, h = "A", j = "B", l = "C", nsteps = 4)
#' @export
predict.P2reg_all <- function(object, newdata, ...) {

  # Check newdata.
  if (!is.data.frame(newdata) || !nrow(newdata))
    stop("`newdata` must be a data frame with at least one row.", call. = FALSE)
  rescaled <- FALSE

  # One tensor per profile: start from the RPE tensor and replace the row of every modelled history by its predicted moves, staying = 1 - moves. Terms not estimable in a history act as 0 (predict.lm drops them); its generic rank-deficiency warning is replaced by one explicit warning below.
  one <- function(r) {
    P <- object$rpe$P
    for (k in names(object$fits)) {
      fit <- object$fits[[k]]
      pm <- withCallingHandlers(
        stats::predict(fit, newdata = newdata[r, , drop = FALSE]),
        warning = function(w) if (grepl("rank-deficient", conditionMessage(w)))
          invokeRestart("muffleWarning"))
      pr <- stats::setNames(as.numeric(pm[1L, ]), colnames(pm))   # keeps names with one move
      row <- object$rpe$P[fit$j, , fit$h]                # destinations not modelled keep their RPE
      if (identical(fit$model, "multinomial")) {
        # the multinomial model is conditional on not moving to the destinations kept at the RPE: rescale its moves by the probability of not going there
        rare <- setdiff(names(row), c(fit$j, names(pr)))
        pr <- pr * (1 - sum(row[rare]))
      }
      row[names(pr)] <- pr
      out_j <- setdiff(names(row), fit$j)
      tot <- sum(row[out_j])
      if (tot > 1) {
        row[out_j] <- row[out_j] / tot
        tot <- 1
        rescaled <<- TRUE
      }
      row[fit$j] <- 1 - tot
      P[fit$j, , fit$h] <- row
    }
    for (a in object$absorbing) P[a, a, ] <- 1
    P
  }
  out <- purrr::map(seq_len(nrow(newdata)), one)
  if (rescaled)
    warning("Predicted move probabilities summed to more than 1 for some history; ",
            "they were rescaled.", call. = FALSE)
  if (any(object$pairs$modelled & nzchar(object$pairs$aliased)))
    warning("Some terms are not estimable in some histories (the covariate is constant ",
            "in their risk set) and were set to 0; see print(object).", call. = FALSE)
  if (length(out) == 1L) out[[1L]] else out
}

# internal: multinomial (baseline-category) logit for one history (h, j). The outcome is the next state among staying in j (the reference category) and the modelled moves: P(X_s = l | X_{s-1} = j, X_{s-2} = h, Z) = exp(eta_l) / (1 + sum_k exp(eta_k)). Rows moving to a destination that is not modelled are left out, so the model is conditional on not moving there. Columns of the design matrix that are not estimable in this risk set (aliased, e.g. a covariate constant in it) are dropped, as glm() does, and recorded. Fitted by Newton-Raphson on the exact log-likelihood (Agresti, 2013, Sec. 8.1), so the fit with ~1 reproduces the observed proportions exactly.
.p2reg_multinom <- function(risk, rhs, formula, jlab, targets, cluster, hlab) {
  dat <- risk[as.character(risk$l) %in% c(jlab, targets), ]
  lev <- c(jlab, targets)
  lev <- lev[lev %in% as.character(dat$l)]
  if (length(lev) < 2L)
    stop("Fewer than two observed outcomes from (h, j) = (", hlab, ", ", jlab, "): nothing to model.", call. = FALSE)

  # Design matrix of the covariates; its terms, factor levels and contrasts are kept for prediction. Rows with missing covariates are dropped.
  fr <- stats::as.formula(paste("~", deparse1(rhs)), env = environment(formula))
  mf <- stats::model.frame(fr, data = dat, na.action = stats::na.omit)
  tt <- stats::terms(mf)
  X <- tryCatch(stats::model.matrix(tt, mf),
                error = function(e) {
                  if (grepl("contrasts can be applied only to factors", conditionMessage(e)))
                    stop("A categorical covariate takes a single value in the risk set of (h, j) = (", hlab, ", ", jlab,
                         "), so its effect cannot be estimated there.", call. = FALSE)
                  stop(e)
                })
  omit <- stats::na.action(mf)
  if (length(omit)) dat <- dat[-omit, ]
  y <- as.character(dat$l)
  q <- qr(X)
  kept <- sort(q$pivot[seq_len(q$rank)])
  aliased <- colnames(X)[-kept]
  X <- X[, kept, drop = FALSE]

  # Fit and covariances: model-based = inverse observed information; with cluster = TRUE, the cluster-robust sandwich by subject (scores summed within subject; small-sample factor G/(G-1) (n-1)/(n-p), as sandwich::vcovCL(type = "HC1"); Zeileis, Koll and Graham, 2020).
  Y <- outer(y, lev, "==") * 1
  fit <- .mn_fit(X, Y)
  cn <- as.vector(t(outer(lev[-1L], colnames(X), paste, sep = ":")))
  V <- fit$vcov
  if (cluster) {
    R <- (Y - fit$probs)[, -1L, drop = FALSE]
    U <- do.call(cbind, lapply(seq_len(ncol(R)), \(k) R[, k] * X))
    Uc <- rowsum(U, dat$id)
    G <- nrow(Uc)
    n <- nrow(X)
    p <- ncol(U)
    V <- V %*% crossprod(Uc) %*% V * (G / (G - 1)) * ((n - 1) / (n - p))
  }
  dimnames(V) <- list(cn, cn)
  B <- fit$coef
  dimnames(B) <- list(lev[-1L], colnames(X))

  list(coef = B, vcov = V, levels = lev, terms = tt,
       xlevels = stats::.getXlevels(tt, mf), contrasts = attr(X, "contrasts"),
       kept = colnames(X), aliased = aliased, loglik = fit$loglik,
       converged = fit$converged, iter = fit$iter, n = nrow(X),
       n.excluded = nrow(risk) - nrow(dat) - length(omit))
}

# internal: Newton-Raphson for the baseline-category logit. X is the n x p design matrix, Y the n x K indicator matrix of the outcomes (reference first). Coefficients are stacked outcome-major. The score of outcome k is X'(Y_k - P_k) and the information block (k, m) is X' diag(P_k (1[k = m] - P_m)) X. Steps are halved when the log-likelihood does not increase. Separation shows as non-convergence (coefficients drifting to infinity), reported with a warning.
.mn_fit <- function(X, Y, maxit = 100L, tol = 1e-10) {
  K1 <- ncol(Y) - 1L
  p <- ncol(X)
  B <- matrix(0, K1, p)
  ll <- function(B) sum(Y * log(pmax(.mn_probs(X, B), 1e-300)))
  info <- function(P) {
    I <- matrix(0, K1 * p, K1 * p)
    for (k in seq_len(K1)) for (m in seq_len(K1)) {
      w <- P[, k + 1L] * ((k == m) - P[, m + 1L])
      I[(k - 1L) * p + seq_len(p), (m - 1L) * p + seq_len(p)] <- crossprod(X, w * X)
    }
    I
  }
  cur <- ll(B)
  converged <- FALSE
  for (it in seq_len(maxit)) {
    P <- .mn_probs(X, B)
    U <- as.vector(crossprod(X, Y[, -1L, drop = FALSE] - P[, -1L, drop = FALSE]))   # p x (K-1), stacked outcome-major
    I <- info(P)
    step <- tryCatch(solve(I, U), error = function(e) qr.solve(I + diag(1e-8, nrow(I)), U))
    Bs <- matrix(step, K1, p, byrow = TRUE)
    a <- 1
    repeat {
      new <- ll(B + a * Bs)
      if (new >= cur - 1e-12 || a < 1e-6) break
      a <- a / 2
    }
    B <- B + a * Bs
    done <- max(abs(a * step)) < tol || abs(new - cur) < tol * (abs(cur) + tol)
    cur <- new
    if (done) { converged <- TRUE; break }
  }
  P <- .mn_probs(X, B)
  V <- tryCatch(solve(info(P)), error = function(e) .ginv_sym(info(P)))
  if (!converged || any(abs(B) > 20))
    warning("The multinomial model did not converge or has very large coefficients: ",
            "probably (quasi-)complete separation; estimates and standard errors are unreliable.",
            call. = FALSE)
  list(coef = B, vcov = V, probs = P, loglik = cur, converged = converged, iter = it)
}

# internal: Moore-Penrose generalised inverse of a symmetric matrix (eigendecomposition), for a singular information matrix.
.ginv_sym <- function(A) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  pos <- e$values > max(e$values) * 1e-10
  e$vectors[, pos, drop = FALSE] %*% (t(e$vectors[, pos, drop = FALSE]) / e$values[pos])
}

# internal: probabilities of the multinomial logit -> n x K matrix (reference outcome first) from the design matrix and the (K-1) x p coefficient matrix.
.mn_probs <- function(X, B) {
  eta <- cbind(0, X %*% t(B))
  eta <- eta - apply(eta, 1L, max)            # numerical stability
  e <- exp(eta)
  e / rowSums(e)
}

# internal: predicted probabilities of a multinomial fit for new covariate profiles -> n x K matrix with the outcome levels as columns.
.mn_predict <- function(m, newdata) {
  tt <- stats::delete.response(m$terms)
  mf <- stats::model.frame(tt, newdata, xlev = m$xlevels, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mf, contrasts.arg = m$contrasts)[, m$kept, drop = FALSE]
  P <- .mn_probs(X, m$coef)
  dimnames(P) <- list(rownames(newdata), m$levels)
  P
}
