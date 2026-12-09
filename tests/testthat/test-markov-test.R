test_that("markov_test flags a genuinely history-dependent transition", {
  fit <- toy_fit(n = 6000, seed = 21)   # A -> B -> B 0.6 vs B -> B -> B 0.3
  mt <- markov_test(fit, method = "wald")
  expect_s3_class(mt, "markov_test")
  row <- mt[mt$j == "B" & mt$l == "C", ]
  expect_equal(nrow(row), 1)
  expect_equal(row$K, 2)
  expect_equal(row$df, 1)
  expect_true(row$p.value < 0.001)
  ## Cochran's Q by hand
  e <- fit$estimate[fit$estimate$j == "B" & fit$estimate$l == "C", ]
  w <- 1 / e$se^2
  pbar <- sum(w * e$p) / sum(w)
  expect_equal(row$statistic, sum(w * (e$p - pbar)^2))
  expect_equal(row$pooled, pbar)
})

test_that("markov_test(method = 'lrt') matches the likelihood-ratio statistic by hand", {
  fit <- toy_fit(n = 1500, seed = 3)
  mt <- markov_test(fit, method = "lrt")
  e <- fit$estimate
  N <- e$n.trans[e$l == "C"]
  Y <- e$at.risk[e$l == "C"]
  pbar <- sum(N) / sum(Y)
  G2 <- 2 * sum(N * log(N / (Y * pbar)) + (Y - N) * log((Y - N) / (Y * (1 - pbar))))
  expect_equal(mt$statistic[mt$l == "C"], G2, tolerance = 1e-10)
  expect_equal(mt$pooled[mt$l == "C"], pbar)
  ## with two destinations the joint (per-state) test is the same statistic
  ms <- markov_test(fit, method = "lrt", by = "state")
  expect_equal(ms$statistic, G2, tolerance = 1e-10)
  expect_equal(ms$df, 1L)
  expect_s3_class(ms, "markov_test")
  expect_output(print(ms), "per current state")
  expect_output(print(mt), "Likelihood-ratio")
})

test_that("the LRT pooled estimate is the first-order P1est estimate", {
  d <- prep2(toy_panel(1500, seed = 4), states = c("A", "B", "C"))
  mt <- markov_test(P2est(d), method = "lrt")
  expect_equal(mt$pooled[mt$l == "C"], P1est(d, B = 0)$P["B", "C"])
})

test_that("markov_test does not reject a first-order chain", {
  st <- c("A", "B", "C")
  P1 <- matrix(c(.70, .25, .05, .20, .60, .20, 0, 0, 1), 3, byrow = TRUE, dimnames = list(st, st))
  set.seed(21)
  pan <- simulate2(3000, array(P1, c(3, 3, 3), dimnames = list(st, st, st)), P1, init = c(A = 1, B = 0, C = 0))
  fit <- P2est(prep2(pan, states = st))
  expect_true(all(markov_test(fit, method = "lrt", by = "state")$p.value > 0.001))
  expect_true(all(markov_test(fit, method = "wald")$p.value > 0.001))
  expect_true(all(markov_test(fit)$p.value > 0.001))
})

test_that("markov_test adds Holm-adjusted p-values", {
  fit <- P2est(prep2(toy_panel(2000, seed = 4), states = c("A", "B", "C")))
  mt <- markov_test(fit, method = "lrt")
  expect_equal(mt$p.adj, stats::p.adjust(mt$p.value, "holm"))
  expect_equal(markov_test(fit, method = "lrt", p.adjust = "none")$p.adj, mt$p.value)
})

test_that("markov_test checks its arguments and returns an empty table when nothing is testable", {
  fit <- toy_fit()
  expect_error(markov_test(fit, min.h = 1), "min.h")
  expect_error(markov_test(fit, method = "wald", by = "state"), "logrank")
  expect_warning(mt <- markov_test(fit, method = "wald", min.h = 5), "min.h")
  expect_equal(nrow(mt), 0)
  expect_true(all(c("j", "l", "K", "df", "statistic", "p.value", "pooled", "p.adj") %in% names(mt)))
  expect_output(print(mt), "0 test")
})

## A model in which A -> B happens at a random time, so that the two histories
## of B (just arrived from A, or already in B) share the same times.
staggered_tensor <- function() {
  st <- c("A", "B", "C")
  P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
  P["A", "A", ] <- 0.7; P["A", "B", ] <- 0.3
  P["B", "B", "A"] <- 0.6; P["B", "C", "A"] <- 0.4
  P["B", "B", "B"] <- 0.3; P["B", "C", "B"] <- 0.7
  P["C", "C", ] <- 1
  P
}
staggered_data <- function(n = 800, seed = 1, tensor = staggered_tensor()) {
  set.seed(seed)
  first <- tensor[, , "A"]
  prep2(simulate2(n, tensor, first, init = c(A = 1, B = 0, C = 0)), states = c("A", "B", "C"))
}

test_that("the log-rank test is the Cochran-Mantel-Haenszel test stratified by time", {
  d <- staggered_data()
  ms <- markov_test(d, by = "state")
  cj <- d$N[d$N$j == "B", ]
  cj$h <- as.character(cj$h); cj$l <- as.character(cj$l)
  tab <- stats::xtabs(N ~ h + l + s, data = cj)
  tab <- tab[, , apply(tab, 3, sum) > 1, drop = FALSE]
  cmh <- stats::mantelhaen.test(tab, correct = FALSE)
  expect_equal(ms$statistic[ms$j == "B"], unname(cmh$statistic), tolerance = 1e-10)
  expect_equal(ms$df[ms$j == "B"], 1L)
  ## with two destinations, one test per state: the move out of B is reported once
  mt <- markov_test(d)
  expect_equal(sum(mt$j == "B"), 1L)
  expect_equal(mt$l[mt$j == "B"], "C")
  expect_equal(mt$statistic[mt$j == "B"], ms$statistic[ms$j == "B"], tolerance = 1e-10)
  expect_true(mt$p.value[mt$j == "B"] < 1e-6)
  expect_equal(attr(mt, "method"), "logrank")
  expect_output(print(mt), "Log-rank")
  ## a P2est fit gives the same test
  expect_equal(markov_test(P2est(d))$statistic, mt$statistic)
})

test_that("the log-rank test needs histories observed at the same times", {
  ## in the toy model everybody enters B at time 1, so (A, B) and (B, B) never share a time
  fit <- toy_fit(n = 2000)
  expect_warning(mt <- markov_test(fit), "nothing to test")
  expect_equal(nrow(mt), 0)
  expect_true(nrow(markov_test(fit, method = "lrt")) > 0)
})

test_that("the log-rank test does not reject a first-order chain", {
  P <- staggered_tensor()
  P["B", , "A"] <- P["B", , "B"]                       # B no longer depends on the history
  d <- staggered_data(3000, seed = 5, tensor = P)
  expect_true(all(markov_test(d)$p.value > 0.001))
  expect_true(all(markov_test(d, by = "state")$p.value > 0.001))
})

test_that("history = 'entry' groups by the state the sojourn was entered from", {
  st <- c("A", "B", "C", "D")
  P <- array(0, c(4, 4, 4), dimnames = list(st, st, st))
  P["A", c("A", "B", "C"), ] <- c(0.6, 0.2, 0.2)
  P["B", c("B", "C", "D"), ] <- c(0.7, 0.2, 0.1)
  P["C", c("C", "D"), "A"] <- c(0.8, 0.2)              # arrived in C from A
  P["C", c("C", "D"), "B"] <- c(0.4, 0.6)              # arrived in C from B
  P["C", c("C", "D"), "C"] <- c(0.6, 0.4)
  P["D", "D", ] <- 1
  set.seed(3)
  d <- prep2(simulate2(1500, P, P[, , "A"], init = c(A = 1, B = 0, C = 0, D = 0)), states = st)
  ## the counts by entry state: C is entered from A or from B, never from C
  e <- markov_test(d, history = "entry", by = "state")
  expect_true("C" %in% e$j)
  expect_equal(e$K[e$j == "C"], 2L)
  expect_equal(attr(e, "history"), "entry")
  expect_output(print(e), "entered")
  expect_error(markov_test(P2est(d), history = "entry"), "prep2")
  ## the entry state is the previous distinct state
  mv <- d$moves[!is.na(d$moves$entered_from), ]
  expect_true(all(as.character(mv$entered_from) != as.character(mv$j)))
})
