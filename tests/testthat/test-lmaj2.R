## Staggered model: A -> B at a random time; in B the exit to C depends on
## whether the subject has just arrived (h = A) or was already in B (h = B).
lm_tensor <- function() {
  st <- c("A", "B", "C")
  P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
  P["A", "A", ] <- 0.7; P["A", "B", ] <- 0.3
  P["B", "B", "A"] <- 0.6; P["B", "C", "A"] <- 0.4
  P["B", "B", "B"] <- 0.3; P["B", "C", "B"] <- 0.7
  P["C", "C", ] <- 1
  P
}
lm_panel <- function(n, seed) {
  set.seed(seed)
  simulate2(n, lm_tensor(), lm_tensor()[, , "A"], init = c(A = 1, B = 0, C = 0))
}

test_that("LMAJ2 equals the empirical proportions without censoring", {
  pan <- lm_panel(2000, 1)
  d <- prep2(pan)
  lm <- LMAJ2(d, j = "B", t = 3, nsteps = 4, B = 0)
  ## carry the absorbing state forward and count directly
  full <- tidyr::complete(pan, id, time = 0:max(pan$time))
  full <- tidyr::fill(dplyr::group_by(full, id), state)
  full <- dplyr::ungroup(full)
  at <- function(tt) stats::setNames(as.character(full$state[full$time == tt]), full$id[full$time == tt])
  x2 <- at(2); x3 <- at(3)
  ids <- names(x3)[x3 == "B" & x2[names(x3)] == "A"]
  ids <- intersect(ids, as.character(d$moves$id[d$moves$s == 4]))
  for (n in 1:4) {
    xn <- at(3 + n)
    expect_equal(lm$prob$estimate[lm$prob$group == "A" & lm$prob$step == n & lm$prob$state == "C"],
                 mean(xn[ids] == "C"))
  }
  ## every group's probabilities add up to 1
  sums <- stats::aggregate(estimate ~ group + step, data = lm$prob, FUN = sum)
  expect_equal(sums$estimate, rep(1, nrow(sums)))
  expect_equal(nrow(lm$diff), 0)
})

test_that("LMAJ2 agrees with the n-step predictions of a homogeneous second-order model", {
  d <- prep2(lm_panel(20000, 2))
  lm <- LMAJ2(d, j = "B", t = 2, nsteps = 3, B = 0)
  for (h in c("A", "B")) {
    truth <- ckequations(lm_tensor(), h = h, j = "B", l = "B", nsteps = 3)
    est <- lm$prob$estimate[lm$prob$group == h & lm$prob$state == "B"]
    expect_equal(est, truth, tolerance = 0.05)
  }
  ## the first-order landmark estimate mixes the two histories
  lmaj <- lm$prob$estimate[lm$prob$group == "LMAJ" & lm$prob$state == "B" & lm$prob$step == 1]
  expect_true(lmaj > 0.3 && lmaj < 0.6)
})

test_that("LMAJ2 gives paired bootstrap intervals of the difference from the first-order estimate", {
  d <- prep2(lm_panel(3000, 3))
  lm <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 60, seed = 1)
  expect_s3_class(lm, "LMAJ2")
  expect_equal(dim(lm$boot), c(nrow(lm$prob), 60L))   # one row per estimate
  dC <- lm$diff[lm$diff$state == "C" & lm$diff$step == 1, ]
  ## just arrived (A) leaves less to C than all subjects in B; already in B leaves more
  expect_true(dC$upper[dC$group == "A"] < 0)
  expect_true(dC$lower[dC$group == "B"] > 0)
  expect_true(all(lm$prob$lower <= lm$prob$estimate + 1e-12, na.rm = TRUE))
  expect_output(print(lm), "landmark Aalen-Johansen")
  ## the same seed gives the same replicates
  lm2 <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 60, seed = 1)
  expect_equal(lm$diff, lm2$diff)
  ## Markov AJ as baseline
  lmM <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 20, seed = 1, baseline = "Markov AJ")
  expect_equal(unique(lmM$diff$baseline), "Markov AJ")
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(lm, state = "C"))
})

test_that("LMAJ2 checks its arguments", {
  d <- prep2(lm_panel(300, 4))
  expect_error(LMAJ2(d, j = "Z", t = 2), "not found")
  expect_error(LMAJ2(d, j = "B", t = 500), "Nobody")
  expect_error(LMAJ2(d, j = "B", t = "a"), "landmark")
  expect_error(LMAJ2(d, j = "B", t = 2, pool = NA), "pool")
  expect_warning(LMAJ2(d, j = "B", t = 2, B = 0, min.n = 1e6), "min.n")
})

test_that("as_msdata() + mstate reproduce the Markov and landmark AJ of LMAJ2 exactly (Breslow ties)", {
  skip_if_not_installed("mstate")
  strata <- survival::strata                 # msfit() needs a literal strata() term
  pan <- lm_panel(1500, 6)
  set.seed(6)
  cens <- 2 + stats::rgeom(1500, 0.1)
  pan <- pan[pan$time <= cens[pan$id], ]
  d <- prep2(pan, states = c("A", "B", "C"), absorbing = "C")
  ms <- as_msdata(d)
  expect_s3_class(ms, "msdata")
  expect_equal(unname(attr(ms, "trans")), unname(as_tmat(d)))
  ## Markov AJ = mstate::probtrans on a null Cox model with Breslow ties
  c0 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans), data = ms, ties = "breslow")
  pt <- suppressWarnings(mstate::probtrans(mstate::msfit(c0, trans = attr(ms, "trans")), predt = 3)[[2]])
  lm <- LMAJ2(d, j = "B", t = 3, nsteps = 4, B = 0)
  idx <- vapply(3 + 1:4, function(tt) max(which(pt$time <= tt)), integer(1))
  expect_equal(pt$pstate3[idx], lm$prob$estimate[lm$prob$group == "Markov AJ" & lm$prob$state == "C"], tolerance = 1e-10)
  ## landmark AJ = mstate's LMAJ construction with Breslow ties
  xs <- mstate::xsect(ms, 3)
  msl <- mstate::cutLMms(ms, LM = 3)
  msl <- msl[msl$id %in% xs$id[xs$state == 2], ]
  msl$trans <- factor(msl$trans)
  c1 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans), data = msl, ties = "breslow")
  m1 <- mstate::msfit(c1, trans = attr(ms, "trans"))
  ## as in mstate::LMAJ(): map the strata back to the original transition numbers
  orig <- as.numeric(c1$xlevels$`strata(trans)`)
  rec <- levels(factor(as.numeric(msl$trans)))
  m1$Haz$trans <- orig[match(as.character(m1$Haz$trans), rec)]
  m1$varHaz$trans1 <- orig[match(as.character(m1$varHaz$trans1), rec)]
  m1$varHaz$trans2 <- orig[match(as.character(m1$varHaz$trans2), rec)]
  pl <- suppressWarnings(mstate::probtrans(m1, predt = 3)[[2]])
  idx <- vapply(3 + 1:4, function(tt) max(which(pl$time <= tt)), integer(1))
  expect_equal(pl$pstate3[idx], lm$prob$estimate[lm$prob$group == "LMAJ" & lm$prob$state == "C"], tolerance = 1e-10)
})

test_that("as_msdata() codes sojourns, censoring and covariates", {
  p <- data.frame(id = c(1, 1, 1, 1, 2, 2), time = c(0, 1, 2, 3, 0, 1),
                  state = c("A", "A", "B", "C", "A", "B"), age = c(50, 50, 50, 50, 60, 60))
  d <- prep2(p, states = c("A", "B", "C"), absorbing = "C", covariates = "age")
  ms <- as_msdata(d)
  ## subject 1: A on [0, 2) -> B; B on [2, 3) -> C; subject 2: A on [0, 1) -> B, B censored at 1.5
  s1 <- ms[ms$id == 1 & ms$status == 1, ]
  expect_equal(s1$Tstart, c(0, 2)); expect_equal(s1$Tstop, c(2, 3))
  s2 <- ms[ms$id == 2 & ms$from == 2, ]
  expect_true(all(s2$Tstop == 1.5 & s2$status == 0))
  expect_true(all(ms$age[ms$id == 2] == 60))
  tm <- matrix(NA, 3, 3); tm[1, 2] <- 1L
  expect_error(as_msdata(d, tmat = tm), "not allowed")
})

test_that("LMAJ2 with several landmarks: separate estimates equal single calls; pooled estimates are consistent", {
  d <- prep2(lm_panel(6000, 7))
  l3 <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 0)
  lm <- LMAJ2(d, j = "B", t = c(4, 3, 2), nsteps = 3, B = 10, seed = 1)
  expect_equal(sort(unique(lm$prob$landmark)), c(2, 3, 4))
  x <- lm$prob[lm$prob$landmark == 3, ]
  expect_equal(x$estimate, l3$prob$estimate)
  expect_equal(x$time, 3 + x$step)
  expect_output(print(lm), "t = 4")
  ## differences are computed within each landmark
  expect_equal(sort(unique(lm$diff$landmark)), c(2, 3, 4))
  ## pooled: one estimate per group, on the time since the landmark; close to the truth of the homogeneous model
  lp <- LMAJ2(d, j = "B", t = 2:5, nsteps = 3, B = 20, seed = 1, pool = TRUE)
  expect_true(all(is.na(lp$prob$landmark)) && all(is.na(lp$prob$time)))
  expect_output(print(lp), "landmarks pooled")
  for (h in c("A", "B")) {
    est <- lp$prob$estimate[lp$prob$group == h & lp$prob$state == "C"]
    expect_equal(est, ckequations(lm_tensor(), h, "B", "C", 3), tolerance = 0.03)
  }
  ## pooling gains precision over a single landmark
  se1 <- lm$prob$se[lm$prob$landmark == 3 & lm$prob$group == "A" & lm$prob$state == "C"]
  sep <- lp$prob$se[lp$prob$group == "A" & lp$prob$state == "C"]
  expect_true(mean(sep) < mean(se1))
  ## a single pooled landmark is the unpooled estimate
  l1 <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 0, pool = TRUE)
  expect_equal(l1$prob$estimate, l3$prob$estimate)
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(lp, state = "C"))
  expect_invisible(plot(lm, state = "C", landmark = 4))
  expect_error(plot(lm, state = "C", landmark = 9), "landmark")
})

test_that("LMAJ2 with covariates: ~1 is the estimator without covariates; a correct model recovers the truth", {
  st <- c("A", "B", "C")
  expit <- function(x) 1 / (1 + exp(-x))
  tensor_z <- function(z) {
    P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
    pAB <- expit(qlogis(0.3) + 0.4 * z)
    P["A", "A", ] <- 1 - pAB; P["A", "B", ] <- pAB
    P["B", "C", "A"] <- expit(qlogis(0.4) + 0.6 * z); P["B", "B", "A"] <- 1 - P["B", "C", "A"]
    P["B", "C", "B"] <- expit(qlogis(0.6) + 0.6 * z); P["B", "B", "B"] <- 1 - P["B", "C", "B"]
    P["C", "C", ] <- 1
    P
  }
  set.seed(9)
  n <- 5000
  z <- stats::rnorm(n)
  pan <- do.call(rbind, lapply(seq_len(n), function(i) {
    P <- tensor_z(z[i]); x <- "A"; h <- "A"; path <- x
    for (s in 1:10) { if (x == "C") break; nx <- sample(st, 1, prob = P[x, , h]); h <- x; x <- nx; path <- c(path, x) }
    data.frame(id = i, time = seq_along(path) - 1L, state = path, z = z[i])
  }))
  d <- prep2(pan, states = st, absorbing = "C", covariates = "z")
  l0 <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 0)
  l1 <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 0, formula = ~1)
  expect_equal(l1$prob$estimate, l0$prob$estimate, tolerance = 1e-10)
  nd <- data.frame(z = c(-1, 1))
  lc <- LMAJ2(d, j = "B", t = 3, nsteps = 3, B = 20, seed = 1, formula = ~ z, newdata = nd)
  expect_true(all(c("profile") %in% names(lc$prob)))
  for (p in 1:2) for (h in c("A", "B")) {
    est <- lc$prob$estimate[lc$prob$profile == as.character(p) & lc$prob$group == h & lc$prob$state == "C"]
    expect_lt(max(abs(est - ckequations(tensor_z(nd$z[p]), h, "B", "C", 3))), 0.06)   # sampling error ~ 0.02-0.03
  }
  ## every profile and group gives a probability distribution at every step
  sums <- stats::aggregate(estimate ~ group + profile + step, data = lc$prob, FUN = sum)
  expect_equal(sums$estimate, rep(1, nrow(sums)), tolerance = 1e-10)
  ## differences are paired within profile
  expect_true(all(c("profile", "diff") %in% names(lc$diff)))
  expect_output(print(lc), "covariates: ~z")
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(lc, state = "C", profile = "2"))
  ## argument checks
  expect_error(LMAJ2(d, j = "B", t = 3, formula = ~ z), "newdata")
  expect_error(LMAJ2(d, j = "B", t = 3, formula = ~ age, newdata = nd), "not covariates")
  expect_error(LMAJ2(d, j = "B", t = 3, newdata = nd), "formula")
  expect_error(LMAJ2(d, j = "B", t = 3, formula = y ~ z, newdata = nd), "one-sided")
})

test_that("LMAJ2 reports covariates that are constant within a group", {
  pan <- lm_panel(1500, 8)
  ## g = 1 for subjects who reached B by time 2: at the landmark t = 3, constant within each history
  first_B <- tapply(pan$time[pan$state == "B"], pan$id[pan$state == "B"], min)
  pan$g <- as.integer(!is.na(first_B[as.character(pan$id)]) & first_B[as.character(pan$id)] <= 2)
  d <- prep2(pan, covariates = "g")
  lm <- suppressWarnings(LMAJ2(d, j = "B", t = 3, nsteps = 2, B = 0, formula = ~ g,
                               newdata = data.frame(g = 0:1)))
  cst <- lm$notes[lm$notes$issue == "not estimable", ]
  expect_true(all(c("A", "B") %in% cst$group))
  expect_output(print(lm), "not estimable")
  ## within a history the covariate has no estimable effect: both profiles get the same estimate
  eA <- lm$prob[lm$prob$group == "A" & lm$prob$state == "C", ]
  expect_equal(eA$estimate[eA$profile == "1"], eA$estimate[eA$profile == "2"])
})

test_that("LMAJ2 supermodel: landmark time and step as covariates of the pooled landmarks", {
  st <- c("A", "B", "C")
  ## calendar-time effect on B -> C: logit = q_h + g (u - 5)
  g <- 0.3
  pBC <- function(h, u) stats::plogis(c(A = qlogis(0.35), B = qlogis(0.2))[[h]] + g * (u - 5))
  set.seed(4)
  pan <- do.call(rbind, lapply(seq_len(4000), function(i) {
    x <- "A"; h <- "A"; path <- x
    for (u in 1:12) {
      nx <- if (x == "A") sample(c("A", "B"), 1, prob = c(0.7, 0.3)) else if (stats::runif(1) < pBC(h, u)) "C" else "B"
      h <- x; x <- nx; path <- c(path, x)
      if (x == "C") break
    }
    data.frame(id = i, time = seq_along(path) - 1L, state = path)
  }))
  d <- prep2(pan, states = st, absorbing = "C")
  truth <- function(h, n) {
    p <- c(AB = 0, BB = 0, C = 0); p[paste0(h, "B")] <- 1
    for (k in seq_len(n)) {
      u <- 5 + k; pa <- pBC("A", u); pb <- pBC("B", u)
      p <- c(AB = 0, BB = p[["AB"]] * (1 - pa) + p[["BB"]] * (1 - pb), C = p[["C"]] + p[["AB"]] * pa + p[["BB"]] * pb)
    }
    p[["C"]]
  }
  tr <- c(sapply(1:3, truth, h = "A"), sapply(1:3, truth, h = "B"))
  get <- function(f, prof = NULL) {
    x <- f$prob[f$prob$state == "C" & f$prob$group %in% c("A", "B"), ]
    if (!is.null(prof)) x <- x[x$profile == prof, ]
    x$estimate[order(x$group, x$step)]
  }
  pooled <- get(LMAJ2(d, j = "B", t = 2:8, nsteps = 3, B = 0, pool = TRUE))
  nd <- data.frame(landmark = c(3, 5))
  sm <- LMAJ2(d, j = "B", t = 2:8, nsteps = 3, B = 0, pool = TRUE, formula = ~ landmark, newdata = nd)
  ## the supermodel evaluated at t = 5 recovers the truth; plain pooling is biased (it averages landmarks with different risks, weighted towards the early ones, which have more subjects in B)
  expect_lt(max(abs(get(sm, "2") - tr)), 0.04)
  expect_gt(mean(abs(pooled - tr)), mean(abs(get(sm, "2") - tr)) + 0.02)
  ## an earlier landmark has lower risk; the time column is the profile's landmark + step
  expect_true(all(get(sm, "1") < get(sm, "2")))
  expect_equal(sort(unique(sm$prob$time[sm$prob$profile == "2"])), 6:8)
  expect_true(all(is.na(sm$prob$landmark)))
  ## step-only terms are absorbed by the per-step baselines (no note); interactions with step are estimable
  s1 <- LMAJ2(d, j = "B", t = 2:8, nsteps = 3, B = 0, pool = TRUE, formula = ~ step, newdata = data.frame(x = 1))
  p0 <- LMAJ2(d, j = "B", t = 2:8, nsteps = 3, B = 0, pool = TRUE, formula = ~ 1)
  expect_equal(s1$prob$estimate, p0$prob$estimate, tolerance = 1e-8)
  expect_null(s1$notes)
  si <- LMAJ2(d, j = "B", t = 2:8, nsteps = 3, B = 0, pool = TRUE, formula = ~ landmark * step, newdata = nd)
  expect_null(si$notes)
  expect_lt(max(abs(get(si, "2") - tr)), 0.05)
  sums <- stats::aggregate(estimate ~ group + profile + step, data = si$prob, FUN = sum)
  expect_equal(sums$estimate, rep(1, nrow(sums)), tolerance = 1e-10)
  ## argument checks
  expect_error(LMAJ2(d, j = "B", t = 5, formula = ~ landmark, newdata = data.frame(landmark = 5)), "pool")
  expect_error(LMAJ2(d, j = "B", t = 2:8, pool = TRUE, formula = ~ landmark, newdata = data.frame(x = 5)), "newdata")
  expect_error(LMAJ2(d, j = "B", t = 2:8, pool = TRUE, formula = ~ landmark,
                     newdata = data.frame(landmark = 5, step = 1)), "step")
  pan$step <- 1
  expect_error(LMAJ2(prep2(pan, states = st, absorbing = "C", covariates = "step"), j = "B", t = 2:8, pool = TRUE,
                     formula = ~ step), "reserved")
})
