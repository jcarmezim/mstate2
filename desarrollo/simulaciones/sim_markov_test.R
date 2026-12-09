## Calibración y potencia de markov_test(): log-rank estratificado por tiempo,
## razón de verosimilitudes (Anderson-Goodman) y Wald (Cochran Q).
## Uso: Rscript desarrollo/simulaciones/sim_markov_test.R   (desde la raíz del paquete)
suppressMessages(pkgload::load_all(".", quiet = TRUE))

## Simulador de una cadena en tiempo discreto cuya probabilidad de transición
## puede depender del tiempo s y del estado previo h: P(X_s = . | X_{s-1} = j, X_{s-2} = h)
## = prob(j, h, s). Estados A, B, C (C absorbente); todos empiezan en A en t = 0.
sim_chain <- function(n, prob, horizon = 15) {
  st <- c("A", "B", "C")
  out <- vector("list", n)
  for (i in seq_len(n)) {
    x <- "A"; h <- NA
    path <- x
    for (s in seq_len(horizon)) {
      if (x == "C") break
      nx <- sample(st, 1, prob = prob(x, h, s))
      h <- x; x <- nx
      path <- c(path, x)
    }
    out[[i]] <- data.frame(id = i, time = seq_along(path) - 1L, state = path)
  }
  do.call(rbind, out)
}

## Escenario 1: primer orden homogéneo.
p_hom <- function(j, h, s) switch(j, A = c(.80, .15, .05), B = c(.10, .80, .10))
## Escenario 2: primer orden NO homogéneo: la salida B -> C crece con el tiempo y
## la mezcla de historias en B (recién llegado desde A vs. ya en B) cambia con s.
p_nonhom <- function(j, h, s) {
  if (j == "A") return(c(.80, .15, .05))
  pc <- min(.05 + .03 * s, .6)
  c(.10, 1 - .10 - pc, pc)
}
## Escenario 3 (potencia): segundo orden, el recién llegado a B sale menos hacia C.
p_second <- function(j, h, s) {
  if (j == "A") return(c(.80, .15, .05))
  if (identical(h, "A")) c(.10, .84, .06) else c(.10, .80, .10)
}

one_rep <- function(prob, n) {
  d <- prep2(sim_chain(n, prob), states = c("A", "B", "C"), absorbing = "C")
  res <- c()
  for (m in c("logrank", "lrt", "wald")) {
    mt <- suppressWarnings(markov_test(d, method = m, p.adjust = "none"))
    res[paste0(m, ".rej")] <- mean(mt$p.value < 0.05)        # por contraste
    res[paste0(m, ".fwer")] <- any(p.adjust(mt$p.value, "holm") < 0.05)
  }
  res
}

set.seed(2026)
R <- as.integer(Sys.getenv("R_REPS", "300"))
tab <- rbind(
  "1. primer orden homogéneo (n = 300)"    = rowMeans(replicate(R, one_rep(p_hom, 300))),
  "2. primer orden no homogéneo (n = 300)" = rowMeans(replicate(R, one_rep(p_nonhom, 300))),
  "3. segundo orden, potencia (n = 300)"   = rowMeans(replicate(R, one_rep(p_second, 300))))
print(round(tab, 3))
saveRDS(tab, "desarrollo/simulaciones/res_markov_test.rds")
