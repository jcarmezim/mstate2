## LMAJ2() con landmarks agrupados y el tiempo del landmark como covariable ("supermodelo",
## van Houwelingen, 2007). Cadena de segundo orden NO homogénea: la probabilidad de B -> C
## depende de la historia (estado anterior) y del tiempo de calendario u del paso,
##   logit P(B -> C | X_{u-1} = B, X_{u-2} = h) = q_h + g (u - 5),  q_A = logit 0.35, q_B = logit 0.20,
## y A -> B tiene probabilidad 0.3 constante. Objetivo: P(X_{5+n} = C | X_5 = B, X_4 = h), n = 1..4.
## Estimadores: (1) un landmark t = 5; (2) landmarks t = 2..8 agrupados sin covariables (sesgado si g != 0:
## mezcla landmarks con riesgos distintos); (3) agrupados con ~ landmark, evaluado en landmark = 5
## (correctamente especificado: g (t_m + v - 5) = g (t_m - 5) + g v, y g v lo absorbe la línea base por paso).
## Uso: Rscript desarrollo/simulaciones/sim_lmaj2_super.R   (desde la raíz del paquete)
## Variables de entorno: N_SUBJ (600), B_BOOT (100), R_REPS (200), GAMMA (0.15).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
st <- c("A", "B", "C")
g <- as.numeric(Sys.getenv("GAMMA", "0.15"))
q <- c(A = qlogis(0.35), B = qlogis(0.20))
pBC <- function(h, u) plogis(q[[h]] + g * (u - 5))
tmax <- 13; tstar <- 5; nst <- 4

## verdad: propagación exacta en pares (anterior, actual) desde (h, B) en t = 5
truth_h <- function(h) {
  d <- c(AB = 0, BB = 0, C = 0); d[paste0(h, "B")] <- 1
  out <- numeric(nst)
  for (n in seq_len(nst)) {
    u <- tstar + n
    pa <- pBC("A", u); pb <- pBC("B", u)
    d <- c(AB = 0, BB = d[["AB"]] * (1 - pa) + d[["BB"]] * (1 - pb), C = d[["C"]] + d[["AB"]] * pa + d[["BB"]] * pb)
    out[n] <- d[["C"]]
  }
  out
}
truth <- c(truth_h("A"), truth_h("B"))

sim_panel <- function(n) {
  do.call(rbind, lapply(seq_len(n), function(i) {
    x <- "A"; h <- "A"; path <- x
    cens <- 3 + stats::rgeom(1, 0.06)
    for (u in seq_len(min(tmax, cens))) {
      nx <- if (x == "A") sample(c("A", "B"), 1, prob = c(0.7, 0.3))
            else if (x == "B") (if (stats::runif(1) < pBC(h, u)) "C" else "B") else "C"
      h <- x; x <- nx; path <- c(path, x)
      if (x == "C") break
    }
    data.frame(id = i, time = seq_along(path) - 1L, state = path)
  }))
}

one_rep <- function(n, B) {
  d <- prep2(sim_panel(n), states = st, absorbing = "C")
  get <- function(f) {
    x <- f$prob[f$prob$state == "C" & f$prob$group %in% c("A", "B"), ]
    x[order(x$group, x$step), ]
  }
  s1 <- get(suppressWarnings(LMAJ2(d, j = "B", t = tstar, nsteps = nst, B = B, min.n = 1)))
  sp <- get(suppressWarnings(LMAJ2(d, j = "B", t = 2:8, nsteps = nst, B = B, min.n = 1, pool = TRUE)))
  ss <- get(suppressWarnings(LMAJ2(d, j = "B", t = 2:8, nsteps = nst, B = B, min.n = 1, pool = TRUE,
                                   formula = ~ landmark, newdata = data.frame(landmark = tstar))))
  f <- function(s) c(cov = s$lower <= truth & truth <= s$upper, b = s$estimate - truth, w = s$upper - s$lower)
  c(f(s1), f(sp), f(ss))
}
N <- as.integer(Sys.getenv("N_SUBJ", "600"))
Bb <- as.integer(Sys.getenv("B_BOOT", "100"))
R <- as.integer(Sys.getenv("R_REPS", "200"))
set.seed(2032)
res <- replicate(R, one_rep(N, Bb))
k <- length(truth)
blk <- function(i) rowMeans(res[(i - 1) * k + seq_len(k), , drop = FALSE], na.rm = TRUE)
tab <- data.frame(celda = paste0("h=", rep(c("A", "B"), each = nst), " n=", rep(1:nst, 2)),
                  verdad = round(truth, 3),
                  cob.1lm = blk(1), cob.pool = blk(4), cob.super = blk(7),
                  sesgo.1lm = round(blk(2), 4), sesgo.pool = round(blk(5), 4), sesgo.super = round(blk(8), 4),
                  anch.1lm = round(blk(3), 3), anch.pool = round(blk(6), 3), anch.super = round(blk(9), 3))
print(tab, row.names = FALSE)
saveRDS(list(tab = tab, N = N, B = Bb, R = R, gamma = g),
        sprintf("desarrollo/simulaciones/res_lmaj2_super_g%s.rds", format(g)))
