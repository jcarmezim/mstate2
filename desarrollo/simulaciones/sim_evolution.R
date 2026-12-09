## Cobertura y anchura de los intervalos de las predicciones a n pasos:
## intervalos de evolución (ckequations sobre P2est) frente a intervalos
## bootstrap percentil (ckequations sobre P2boot). Verdad: Chapman-Kolmogorov
## con el tensor verdadero.
## Uso: Rscript desarrollo/simulaciones/sim_evolution.R   (desde la raíz del paquete)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
st <- c("A", "B", "C")
tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
tens["A", , "A"] <- c(.80, .15, .05); tens["A", , "B"] <- c(.60, .30, .10)
tens["B", , "A"] <- c(.20, .70, .10); tens["B", , "B"] <- c(.05, .80, .15)
tens["C", "C", ] <- 1
first <- rbind(A = c(.8, .15, .05), B = c(.1, .8, .1), C = c(0, 0, 1)); dimnames(first) <- list(st, st)
nsteps <- 8
truth <- ckequations(tens, h = "A", j = "B", l = "C", nsteps = nsteps)

one_rep <- function(n = 150, B = 200) {
  pan <- simulate2(n, tens, first, init = c(A = .5, B = .5, C = 0), maxT = 40)
  pan <- pan[pan$time <= 20, ]
  d <- prep2(pan, check.consecutive = FALSE, absorbing = "C")
  ev <- ckequations(P2est(d), "A", "B", "C", nsteps = nsteps, bounds = TRUE)
  bt <- ckequations(P2boot(d, B = B), "A", "B", "C", nsteps = nsteps, bounds = TRUE)
  c(cov.ev = ev$lower <= truth & truth <= ev$upper, cov.bt = bt$lower <= truth & truth <= bt$upper,
    w.ev = ev$upper - ev$lower, w.bt = bt$upper - bt$lower)
}
set.seed(2029)
R <- as.integer(Sys.getenv("R_REPS", "200"))
m <- rowMeans(suppressWarnings(replicate(R, one_rep())))
tab <- rbind(cobertura.evolucion = m[grep("^cov.ev", names(m))], cobertura.bootstrap = m[grep("^cov.bt", names(m))],
             anchura.evolucion = m[grep("^w.ev", names(m))], anchura.bootstrap = m[grep("^w.bt", names(m))])
colnames(tab) <- paste0("n=", 1:nsteps)
print(round(tab, 3))
saveRDS(tab, "desarrollo/simulaciones/res_evolution.rds")
