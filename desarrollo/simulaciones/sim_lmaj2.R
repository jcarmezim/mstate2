## Cobertura de los intervalos bootstrap de LMAJ2() con censura a la derecha
## independiente. Verdad: modelo de segundo orden homogéneo, cuyas
## probabilidades a n pasos se obtienen exactamente con ckequations().
## Uso: Rscript desarrollo/simulaciones/sim_lmaj2.R   (desde la raíz del paquete)
suppressMessages(pkgload::load_all(".", quiet = TRUE))

st <- c("A", "B", "C")
P <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
P["A", "A", ] <- 0.7; P["A", "B", ] <- 0.3
P["B", c("A", "B", "C"), "A"] <- c(0.1, 0.6, 0.3)   # recién llegado a B
P["B", c("A", "B", "C"), "B"] <- c(0.1, 0.3, 0.6)   # ya estaba en B
P["C", "C", ] <- 1
nsteps <- 4
truth <- list(A = ckequations(P, "A", "B", "C", nsteps = nsteps),
              B = ckequations(P, "B", "B", "C", nsteps = nsteps))

one_rep <- function(n = 500, B = 200) {
  pan <- simulate2(n, P, P[, , "A"], init = c(A = 1, B = 0, C = 0))
  ## censura independiente: último día observado ~ 2 + geométrica(0.08)
  cens <- 2 + stats::rgeom(n, 0.08)
  pan <- pan[pan$time <= cens[pan$id], ]
  d <- prep2(pan, states = st, absorbing = "C")
  lm <- LMAJ2(d, j = "B", t = 3, nsteps = nsteps, B = B)
  out <- c()
  for (h in c("A", "B")) {
    r <- lm$prob[lm$prob$group == h & lm$prob$state == "C", ]
    out[paste0("cov.", h, ".n", 1:nsteps)] <- r$lower <= truth[[h]] & truth[[h]] <= r$upper
    out[paste0("bias.", h, ".n", 1:nsteps)] <- r$estimate - truth[[h]]
  }
  out
}

set.seed(2027)
R <- as.integer(Sys.getenv("R_REPS", "200"))
res <- replicate(R, one_rep())
m <- rowMeans(res)
tab <- rbind(cobertura.hA = m[grep("^cov.A", names(m))], cobertura.hB = m[grep("^cov.B", names(m))],
             sesgo.hA = m[grep("^bias.A", names(m))], sesgo.hB = m[grep("^bias.B", names(m))])
colnames(tab) <- paste0("n=", 1:nsteps)
print(round(tab, 3))
saveRDS(tab, "desarrollo/simulaciones/res_lmaj2.rds")
