## Efecto del tratamiento de los empates de coxph() al usar mstate con datos diarios.
## Se comparan, para P(X_{3+n} = C | X_3 = B), el Aalen-Johansen de primer orden de
## mstate::probtrans() (modelo de Cox nulo estratificado por transición) con empates
## de Breslow y de Efron, frente al estimador discreto de LMAJ2() ("Markov AJ"), y las
## estimaciones landmark (construcción de mstate::LMAJ(), que usa siempre Efron) frente
## a LMAJ2() ("LMAJ") y a la proporción empírica (sin censura).
## Uso: Rscript desarrollo/simulaciones/sim_ties.R   (desde la raíz del paquete; requiere mstate)
suppressMessages({pkgload::load_all(".", quiet = TRUE); library(mstate)})
strata <- survival::strata          # msfit() necesita un término strata() literal
st <- c("A", "B", "C")
tens <- array(0, c(3, 3, 3), dimnames = list(st, st, st))
tens["A", , "A"] <- c(.70, .25, .05); tens["A", , "B"] <- c(.50, .35, .15)
tens["B", , "A"] <- c(.10, .60, .30); tens["B", , "B"] <- c(.20, .50, .30)
tens["C", "C", ] <- 1
set.seed(1)
pan <- simulate2(2000, tens, tens[, , "A"], init = c(A = 1, B = 0, C = 0))
d <- prep2(pan, states = st, absorbing = "C")
ms <- as_msdata(d)
tm <- attr(ms, "trans")
t0 <- 3; nst <- 4
lm <- LMAJ2(d, j = "B", t = t0, nsteps = nst, B = 0)

## Markov AJ con mstate::probtrans(), según los empates
aj_mstate <- function(data, ties) {
  cx <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans), data = data, ties = ties)
  pt <- suppressWarnings(probtrans(msfit(cx, trans = tm), predt = t0)[[2]])
  pt$pstate3[vapply(t0 + 1:nst, \(tt) max(which(pt$time <= tt)), integer(1))]
}
## landmark AJ con la construcción de mstate::LMAJ(), según los empates
lmaj_mstate <- function(ties) {
  xs <- xsect(ms, t0)
  msl <- cutLMms(ms, LM = t0)
  msl <- msl[msl$id %in% xs$id[xs$state == 2], ]
  msl$trans <- factor(msl$trans)
  cx <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans), data = msl, ties = ties)
  m1 <- msfit(cx, trans = tm)
  orig <- as.numeric(cx$xlevels$`strata(trans)`)
  rec <- levels(factor(as.numeric(msl$trans)))
  m1$Haz$trans <- orig[match(as.character(m1$Haz$trans), rec)]
  m1$varHaz$trans1 <- orig[match(as.character(m1$varHaz$trans1), rec)]
  m1$varHaz$trans2 <- orig[match(as.character(m1$varHaz$trans2), rec)]
  pl <- suppressWarnings(probtrans(m1, predt = t0)[[2]])
  pl$pstate3[vapply(t0 + 1:nst, \(tt) max(which(pl$time <= tt)), integer(1))]
}
## proporción empírica entre los que están en B en t0 (sin censura; C es absorbente)
full <- tidyr::fill(dplyr::group_by(tidyr::complete(pan, id, time = 0:max(pan$time)), id), state) |> dplyr::ungroup()
ids <- full$id[full$time == t0 & full$state == "B"]
emp <- vapply(t0 + 1:nst, \(tt) mean(full$state[full$time == tt & full$id %in% ids] == "C"), numeric(1))

tab <- rbind(
  "LMAJ2 'LMAJ' (discreto)"            = lm$prob$estimate[lm$prob$group == "LMAJ" & lm$prob$state == "C"],
  "proporcion empirica"                = emp,
  "mstate landmark, Breslow"           = lmaj_mstate("breslow"),
  "mstate landmark, Efron (= LMAJ())"  = lmaj_mstate("efron"),
  "LMAJ2 'Markov AJ' (discreto)"       = lm$prob$estimate[lm$prob$group == "Markov AJ" & lm$prob$state == "C"],
  "mstate probtrans, Breslow"          = aj_mstate(ms, "breslow"),
  "mstate probtrans, Efron"            = aj_mstate(ms, "efron"))
colnames(tab) <- paste0("n=", 1:nst)
print(round(tab, 3))
saveRDS(tab, "desarrollo/simulaciones/res_ties.rds")
