## Comparación externa de markov_test() con mstate::MarkovTest() (Titman y Putter,
## 2022), para la transición B -> C: nivel y potencia.
## mstate::MarkovTest() trabaja en tiempo continuo, agrupa por el estado ocupado en
## cada tiempo landmark de la malla y obtiene la distribución nula con wild bootstrap.
## Los datos diarios se convierten con as_msdata() (el estado del día t ocupa [t, t+1)).
## Uso: Rscript desarrollo/simulaciones/sim_vs_MarkovTest.R  (requiere mstate >= 0.3.2)
suppressMessages({pkgload::load_all(".", quiet = TRUE); library(mstate)})

## Simulador y escenarios 1-3: los mismos que en sim_markov_test.R.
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

## Escenario 4: efecto de segundo orden mayor.
p_second_big <- function(j, h, s) {
  if (j == "A") return(c(.80, .15, .05))
  if (identical(h, "A")) c(.10, .86, .04) else c(.10, .75, .15)
}

one_rep <- function(prob, n = 300, B = 200) {
  d <- prep2(sim_chain(n, prob), states = c("A", "B", "C"), absorbing = "C")
  lr <- suppressWarnings(markov_test(d, p.adjust = "none"))
  lt <- suppressWarnings(markov_test(d, method = "lrt", p.adjust = "none"))
  p_lr <- lr$p.value[lr$j == "B" & lr$l == "C"]
  p_lt <- lt$p.value[lt$j == "B" & lt$l == "C"]
  ms <- as_msdata(d)
  tr <- attr(ms, "trans")["B", "C"]
  mt <- suppressWarnings(MarkovTest(ms, id = "id", transition = tr, grid = (1:13) + 0.5, B = B))
  c(logrank = if (length(p_lr)) p_lr < 0.05 else NA,
    lrt = if (length(p_lt)) p_lt < 0.05 else NA,
    MarkovTest = mt$p_ch_stat_wb[1] < 0.05)
}

set.seed(2028)
R <- as.integer(Sys.getenv("R_REPS", "200"))
tab <- rbind(
  "1. primer orden homogéneo"    = rowMeans(replicate(R, one_rep(p_hom)), na.rm = TRUE),
  "2. primer orden no homogéneo" = rowMeans(replicate(R, one_rep(p_nonhom)), na.rm = TRUE),
  "3. segundo orden (efecto moderado)" = rowMeans(replicate(R, one_rep(p_second)), na.rm = TRUE),
  "4. segundo orden (efecto grande)"   = rowMeans(replicate(R, one_rep(p_second_big)), na.rm = TRUE))
print(round(tab, 3))
saveRDS(tab, "desarrollo/simulaciones/res_vs_MarkovTest.rds")
