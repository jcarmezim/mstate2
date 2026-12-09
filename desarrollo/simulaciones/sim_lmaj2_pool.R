## LMAJ2() con varios landmarks: un único landmark (t = 3) frente a los landmarks
## t = 2, ..., 6 agrupados (pool = TRUE). Cadena de segundo orden homogénea, en la que
## P(X_{t+n} = C | X_t = B, X_{t-1} = h) no depende de t: la verdad es la de
## Chapman-Kolmogorov. Censura independiente geométrica.
## Uso: Rscript desarrollo/simulaciones/sim_lmaj2_pool.R   (desde la raíz del paquete)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
st <- c("A", "B", "C")
P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
P["A", "A", ] <- 0.7; P["A", "B", ] <- 0.3
P["B", "B", "A"] <- 0.6; P["B", "C", "A"] <- 0.4
P["B", "B", "B"] <- 0.8; P["B", "C", "B"] <- 0.2
P["C", "C", ] <- 1
nst <- 4
truth <- c(A = ckequations(P, "A", "B", "C", nst), B = ckequations(P, "B", "B", "C", nst))

one_rep <- function(n = 400, B = 100) {
  pan <- simulate2(n, P, P[, , "A"], init = c(A = 1, B = 0, C = 0))
  cens <- 2 + stats::rgeom(n, 0.08)
  pan <- pan[pan$time <= cens[pan$id], ]
  d <- prep2(pan, states = st, absorbing = "C")
  get <- function(f) {
    x <- f$prob[f$prob$state == "C" & f$prob$group %in% c("A", "B"), ]
    x[order(x$group, x$step), ]
  }
  s1 <- get(suppressWarnings(LMAJ2(d, j = "B", t = 3, nsteps = nst, B = B, min.n = 1)))
  sp <- get(suppressWarnings(LMAJ2(d, j = "B", t = 2:6, nsteps = nst, B = B, min.n = 1, pool = TRUE)))
  c(cov1 = s1$lower <= truth & truth <= s1$upper, covp = sp$lower <= truth & truth <= sp$upper,
    b1 = s1$estimate - truth, bp = sp$estimate - truth, w1 = s1$upper - s1$lower, wp = sp$upper - sp$lower)
}
set.seed(2031)
R <- as.integer(Sys.getenv("R_REPS", "200"))
res <- replicate(R, one_rep())
k <- length(truth)
blk <- function(i) rowMeans(res[(i - 1) * k + seq_len(k), , drop = FALSE], na.rm = TRUE)
tab <- data.frame(celda = paste0("h=", rep(c("A", "B"), each = nst), " n=", rep(1:nst, 2)),
                  verdad = round(truth, 3),
                  cob.1lm = blk(1), cob.pool = blk(2),
                  sesgo.1lm = round(blk(3), 4), sesgo.pool = round(blk(4), 4),
                  anchura.1lm = round(blk(5), 3), anchura.pool = round(blk(6), 3))
print(tab, row.names = FALSE)
saveRDS(tab, "desarrollo/simulaciones/res_lmaj2_pool.rds")
