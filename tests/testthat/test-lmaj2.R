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
  expect_equal(dim(lm$boot), c(4L, 3L, 3L, 60L))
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
  expect_error(LMAJ2(d, j = "B", t = c(2, 3)), "single")
  expect_warning(LMAJ2(d, j = "B", t = 2, B = 0, min.n = 1e6), "min.n")
})
