## Cobertura y sesgo de LMAJ2() con covariables (formula + newdata).
## Modelo verdadero: cadena de segundo orden A -> B -> C (C absorbente) en la que una
## covariable continua Z ~ N(0, 1) actúa sobre el logit de B -> C con el mismo efecto
## (beta = 0.6) en cada historia; A -> B con logit dependiente de Z (0.4).
## Dentro de cada grupo de historia, el modelo de regresión de LMAJ2 es correcto.
## Verdad: P(X_{3+n} = C | X_3 = B, X_2 = h, Z = z) por Chapman-Kolmogorov con el tensor de z.
## Uso: Rscript desarrollo/simulaciones/sim_lmaj2_cov.R   (desde la raíz del paquete)
## N_SUBJ (pacientes, 600), B_BOOT (réplicas bootstrap, 100) y R_REPS (réplicas, 200) cambian el diseño.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
st <- c("A", "B", "C")
expit <- function(x) 1 / (1 + exp(-x))
tensor_z <- function(z) {
  P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
  pAB <- expit(qlogis(0.3) + 0.4 * z)
  P["A", "A", ] <- 1 - pAB; P["A", "B", ] <- pAB
  pA <- expit(qlogis(0.4) + 0.6 * z)                 # just arrived from A
  pB <- expit(qlogis(0.6) + 0.6 * z)                 # already in B
  P["B", "C", "A"] <- pA; P["B", "B", "A"] <- 1 - pA
  P["B", "C", "B"] <- pB; P["B", "B", "B"] <- 1 - pB
  P["C", "C", ] <- 1
  P
}
sim_cov <- function(n, horizon = 12) {
  z <- stats::rnorm(n)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    P <- tensor_z(z[i])
    x <- "A"; h <- "A"; path <- x
    for (s in seq_len(horizon)) {
      if (x == "C") break
      nx <- sample(st, 1, prob = P[x, , h])
      h <- x; x <- nx; path <- c(path, x)
    }
    out[[i]] <- data.frame(id = i, time = seq_along(path) - 1L, state = path, z = z[i])
  }
  do.call(rbind, out)
}
zs <- c(-1, 0, 1)
nst <- 4
truth <- sapply(zs, \(z) c(A = ckequations(tensor_z(z), "A", "B", "C", nst),
                           B = ckequations(tensor_z(z), "B", "B", "C", nst)))
## truth: rows = (h, n), columns = z

one_rep <- function(n = as.integer(Sys.getenv("N_SUBJ", "600")), B = as.integer(Sys.getenv("B_BOOT", "100"))) {
  pan <- sim_cov(n)
  cens <- 2 + stats::rgeom(n, 0.08)                  # independent censoring
  pan <- pan[pan$time <= cens[pan$id], ]
  d <- prep2(pan, states = st, absorbing = "C", covariates = "z")
  ## covariates, landmark t = 3
  f <- suppressWarnings(LMAJ2(d, j = "B", t = 3, nsteps = nst, B = B,
                              formula = ~ z, newdata = data.frame(z = zs), min.n = 1))
  pc <- f$prob[f$prob$state == "C" & f$prob$group %in% c("A", "B"), ]
  pc <- pc[order(match(pc$profile, as.character(1:3)), pc$group, pc$step), ]
  tr <- as.vector(truth)                              # (h, n) within z
  c(cov = pc$lower <= tr & tr <= pc$upper, bias = pc$estimate - tr, w = pc$upper - pc$lower)
}
set.seed(2030)
R <- as.integer(Sys.getenv("R_REPS", "200"))
res <- replicate(R, one_rep())
k <- length(truth)
lab <- paste0("z=", rep(zs, each = 2 * nst), " h=", rep(rep(c("A", "B"), each = nst), 3), " n=", rep(1:nst, 6))
tab <- data.frame(celda = lab, verdad = round(as.vector(truth), 3),
                  cobertura = rowMeans(res[seq_len(k), ]),
                  sesgo = round(rowMeans(res[k + seq_len(k), ]), 4),
                  anchura = round(rowMeans(res[2 * k + seq_len(k), ]), 3))
print(tab, row.names = FALSE)
cat("\ncobertura media:", round(mean(tab$cobertura), 3), "  sesgo absoluto medio:", round(mean(abs(tab$sesgo)), 4), "\n")
saveRDS(tab, sprintf("desarrollo/simulaciones/res_lmaj2_cov_n%s.rds", Sys.getenv("N_SUBJ", "600")))
