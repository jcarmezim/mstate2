---
title: "Obj. 2b: orden de Markov y modelos de segundo orden en STRIVE (FLU 003 Plus)"
output: github_document
---

<!-- Se ejecuta desde esta carpeta (desarrollo/strive):
       STRIVE_DATA=/ruta/shiny_data.RData Rscript -e 'knitr::knit("obj2b_strive.Rmd")'
     STRIVE_DATA debe contener el objeto `data_msm_mod` (formato msdata de mstate, el de la aplicación Shiny).
     Para probarlo, los datos sintéticos de demostración están en https://github.com/jcarmezim/STRIVE-ShinyAPP
     (shiny_data_demo.RData). B_BOOT fija las réplicas bootstrap (200). -->



> **Datos de demostración (sintéticos).** Generados a partir de los datos reales así: (1) se conserva el **camino** de cada paciente (qué estados visitó y en qué orden); (2) cada **duración** se sustituye por una elegida al azar entre todas las duraciones reales del mismo tipo de transición, de forma independiente en cada visita; (3) las **covariables** se asignan al azar, independientes de la trayectoria. Por tanto se conserva la dependencia del *destino* respecto del estado previo y la forma real de las duraciones de cada transición, pero se pierden la dependencia de las duraciones respecto de la historia y de las duraciones anteriores, el calendario real y todos los efectos de las covariables. Los resultados sirven para comprobar el análisis, **no para interpretarlos clínicamente**. Con los datos reales basta con definir `STRIVE_DATA`.

## 1. Datos y panel diario


```r
e <- new.env(); load(ruta, envir = e)
ms <- e$data_msm_mod
lab <- c("Adm", "NIV", "MV", "ASD", "Disch", "Death")   # ingreso, NIV/HFNC, MV/ECMO, retirada del soporte avanzado, alta, muerte
covs <- c("resp_patho", "age", "gender", "country_cat", "copd", "cardio", "renal")
ev <- ms |> filter(status == 1) |> arrange(pid, Tstart)
c(pacientes = n_distinct(ms$pid), transiciones = nrow(ev))
```

```
#>    pacientes transiciones 
#>         4968         9018
```

```r
table(transicion = paste(lab[ev$from], "->", lab[ev$to]))
```

```
#> transicion
#> Adm -> Death Adm -> Disch    Adm -> MV   Adm -> NIV ASD -> Death ASD -> Disch    MV -> ASD  MV -> Death 
#>           34         2874          154         1906           54         1816          183           94 
#>   NIV -> ASD NIV -> Death    NIV -> MV 
#>         1687           93          123
```

Los tiempos están en días con fracciones (hasta centésimas). Un 21% de las estancias en el ingreso y un 38% de las de
retirada del soporte avanzado duran menos de un día. Si se redondean las fechas de entrada, esos estados desaparecen
del panel diario y aparecen transiciones que no existen (Adm → ASD, NIV → Disch). Como todas las trayectorias siguen
el orden Adm → NIV → MV → ASD → (Disch | Death), se pasan al formato de estancias (como DIVINE) y **cada estado
visitado ocupa al menos un día**: la estancia se redondea con `rnd()` y, si queda en 0, se eleva a 1. Así se conserva
la secuencia de estados, que es lo que determina el orden de Markov. El coste es alargar las estancias muy cortas
(se cuantifica abajo); el §5 repite el test con medios días.


```r
estancias <- function(ms, unidad = 1) {
  ev <- ms |> filter(status == 1) |> arrange(pid, Tstart)
  base <- ms |> group_by(pid) |> slice(1) |> ungroup() |> select(pid, all_of(covs))
  soj <- ev |> mutate(st = lab[from], d = Tstop - Tstart) |> select(pid, st, d) |>
    pivot_wider(names_from = st, values_from = d, values_fill = 0)
  ab <- ev |> group_by(pid) |> summarise(disch = as.integer(any(to == 5)), death = as.integer(any(to == 6)))
  cens <- ms |> group_by(pid) |> filter(!any(status == 1 & to %in% 5:6)) |>
    summarise(st = lab[max(from)], d = max(Tstop) - max(Tstart))       # censurados: tiempo desde la última entrada
  sj <- base |> left_join(soj, by = "pid") |> left_join(ab, by = "pid")
  for (st in setdiff(lab[1:4], names(sj))) sj[[st]] <- 0
  for (k in seq_len(nrow(cens))) sj[sj$pid == cens$pid[k], cens$st[k]] <- cens$d[k]
  sj <- mutate(sj, across(c(Adm, NIV, MV, ASD, disch, death), \(x) replace(x, is.na(x), 0)))
  sube <- sum(sapply(lab[1:4], \(s) sum(sj[[s]] > 0 & rnd(sj[[s]] / unidad) == 0)))
  sj <- mutate(sj, across(c(Adm, NIV, MV, ASD), \(x) ifelse(x > 0, pmax(1, rnd(x / unidad)), 0), .names = "t_{.col}"))
  x <- msprep2(sj, durations = c(Adm = "t_Adm", NIV = "t_NIV", MV = "t_MV", ASD = "t_ASD"),
               outcome = c(Disch = "disch", Death = "death"), id = "pid", keep = covs)
  attr(x, "elevadas") <- sube
  x
}
x <- estancias(ms)
x
```

```
#> <msm2prep>  discrete-time panel ready for prep2()
#>   layout          : sojourn
#>   subjects        : 4968 (4965 absorbed, 3 censored)
#>   panel rows      : 52877 (time 0 - 155)
#>   states (6)      : Adm, NIV, MV, ASD, Disch, Death
#>   absorbing       : Disch, Death
#>   transitions     : 11 types, 9018 in total
#>   issues          : none
```

```r
c(estancias_elevadas_a_un_dia = attr(x, "elevadas"))
```

```
#> estancias_elevadas_a_un_dia 
#>                        1058
```

```r
d <- prep2(x$panel, states = lab, covariates = covs)
```

## 2. Test del orden de Markov

Hipótesis nula: la probabilidad de pasar mañana de $j$ a $\ell$ no depende del estado de ayer, $h$. En cada estado
actual, las historias posibles son quedarse ($h = j$, el paciente ya estaba en $j$) o haber llegado desde un estado
anterior ($h \neq j$, primer día en $j$). Por eso el test detecta tanto la dependencia del estado previo como la del
tiempo pasado en el estado (efecto semi-Markov del primer día).


```r
markov_test(d, by = "state")
```

```
#> <markov_test>  Log-rank (time-stratified Mantel-Haenszel) test of the first-order Markov assumption
#>   H0 (per current state j): P(X_s = . | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   3 test(s); sorted by ascending p-value
#> 
#>    j K L df statistic p.value  p.adj
#>  ASD 3 3  4  714.8545  0.0000 0.0000
#>  NIV 2 4  3    8.4754  0.0371 0.0743
#>   MV 3 3  4    4.4472  0.3489 0.3489
```

```r
mt <- markov_test(d)
mt
```

```
#> <markov_test>  Log-rank (time-stratified Mantel-Haenszel) test of the first-order Markov assumption
#>   H0 (per transition): P(X_s = l | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   10 test(s); sorted by ascending p-value
#> 
#>    j     l K df statistic p.value pooled  p.adj
#>  ASD Disch 3  2  706.6793  0.0000 0.2333 0.0000
#>  ASD   ASD 3  2  680.2537  0.0000 0.7598 0.0000
#>  ASD Death 3  2   11.4292  0.0033 0.0069 0.0264
#>  NIV    MV 2  1    4.7566  0.0292 0.0120 0.2043
#>  NIV   NIV 2  1    4.0563  0.0440 0.8140 0.2640
#>  NIV   ASD 2  1    2.7376  0.0980 0.1649 0.4901
#>   MV   ASD 3  2    2.4912  0.2878 0.0689 1.0000
#>   MV Death 3  2    2.1311  0.3445 0.0354 1.0000
#>  NIV Death 2  1    0.7537  0.3853 0.0091 1.0000
#>   MV    MV 3  2    0.6506  0.7223 0.8957 1.0000
```

```r
mt_lrt <- markov_test(d, method = "lrt")
```

Comparación con las cinco transiciones en las que el manuscrito (con `mstate::MarkovTest()`, Titman y Putter, 2022)
encontró violaciones:


```r
manuscrito <- tibble(j = c("NIV", "NIV", "MV", "MV", "ASD"), l = c("MV", "ASD", "ASD", "Death", "Disch"))
mt_tab <- as_tibble(as.data.frame(mt))
lrt_tab <- as_tibble(as.data.frame(mt_lrt))
manuscrito |>
  left_join(select(mt_tab, j, l, p.logrank = p.adj), by = c("j", "l")) |>
  left_join(select(lrt_tab, j, l, p.lrt = p.adj), by = c("j", "l")) |>
  mutate(across(starts_with("p."), \(p) format.pval(p, digits = 2, eps = 1e-4)))
```

```
#> # A tibble: 5 × 4
#>   j     l     p.logrank p.lrt  
#>   <chr> <chr> <chr>     <chr>  
#> 1 NIV   MV    0.20      < 1e-04
#> 2 NIV   ASD   0.49      0.00046
#> 3 MV    ASD   1.00      1.00000
#> 4 MV    Death 1.00      1.00000
#> 5 ASD   Disch <1e-04    < 1e-04
```

## 3. Modelo de segundo orden frente al de primer orden

Estimaciones de un paso (RPE) de las transiciones desde los estados con más de una historia, y comparación de las
predicciones a 14 días con el primer orden estimado con los mismos pacientes (`P1est()`), con bootstrap pareado.


```r
bt <- P2boot(d, B = B, seed = 1)
p1 <- P1est(bt)
bt$estimate |> filter(j %in% c("NIV", "MV", "ASD"), l != j) |>
  select(h, j, l, p, lower, upper, n.trans, at.risk)
```

```
#> # A tibble: 17 × 8
#>    h     j     l           p    lower   upper n.trans at.risk
#>    <fct> <fct> <fct>   <dbl>    <dbl>   <dbl>   <int>   <int>
#>  1 Adm   NIV   MV    0.0257  0.0186   0.0329       49    1903
#>  2 Adm   NIV   ASD   0.195   0.178    0.213       372    1903
#>  3 Adm   NIV   Death 0.00473 0.00165  0.00781       9    1903
#>  4 Adm   MV    ASD   0.0909  0.0455   0.136        14     154
#>  5 Adm   MV    Death 0.0260  0.000853 0.0511        4     154
#>  6 NIV   NIV   MV    0.00889 0.00687  0.0109       74    8326
#>  7 NIV   NIV   ASD   0.158   0.150    0.166      1315    8326
#>  8 NIV   NIV   Death 0.0101  0.00794  0.0122       84    8326
#>  9 NIV   MV    ASD   0.0488  0.0107   0.0868        6     123
#> 10 NIV   MV    Death 0.0407  0.00575  0.0755        5     123
#> 11 NIV   ASD   Disch 0.532   0.508    0.556       897    1687
#> 12 MV    MV    ASD   0.0685  0.0584   0.0787      163    2378
#> 13 MV    MV    Death 0.0357  0.0283   0.0432       85    2378
#> 14 MV    ASD   Disch 0.519   0.447    0.592        95     183
#> 15 MV    ASD   Death 0.0164  0        0.0348        3     183
#> 16 ASD   ASD   Disch 0.139   0.131    0.148       824    5914
#> 17 ASD   ASD   Death 0.00862 0.00627  0.0110       51    5914
```

```r
dt <- divergence_table(bt, p1, nsteps = 14)
as_tibble(dt) |> filter(diff_steps > 0 | separated_steps > 0)
```

```
#> # A tibble: 16 × 8
#>    j     l     h         n     s separated_steps diff_steps max_abs_diff
#>    <chr> <chr> <chr> <int> <int>           <int>      <int>        <dbl>
#>  1 ASD   Disch ASD      NA    NA              14         14      0.206  
#>  2 ASD   ASD   ASD      NA    NA              14         14      0.196  
#>  3 NIV   ASD   Adm       9    10               8         10      0.0764 
#>  4 ASD   Death NIV       6     7               5         14      0.00884
#>  5 ASD   Disch NIV       5     6               4          5      0.298  
#>  6 ASD   ASD   MV        4     5               3          4      0.295  
#>  7 ASD   ASD   NIV       4     5               3          4      0.291  
#>  8 ASD   Disch MV        4     5               3          3      0.286  
#>  9 NIV   NIV   Adm       2     3               1         14      0.0399 
#> 10 NIV   MV    Adm       2     3               1          5      0.0137 
#> 11 NIV   ASD   NIV       1     2               0         10      0.0796 
#> 12 ASD   Death ASD       1     2               0         14      0.0238 
#> 13 NIV   NIV   NIV       1     2               0         14      0.0205 
#> 14 NIV   MV    NIV       1     2               0         14      0.00767
#> 15 NIV   Death Adm       1     2               0         14      0.00555
#> 16 NIV   Death NIV       1     2               0          1      0.00163
```


```r
co <- compare_order(bt, p1, h = c("NIV", "MV", "ASD"), j = "ASD", l = "Disch", nsteps = 14)
divergence(co)
```

```
#>     h  n  s separated_steps diff_steps max_abs_diff
#> 1 ASD NA NA              14         14    0.2064574
#> 2 NIV  5  6               4          5    0.2984140
#> 3  MV  4  5               3          3    0.2858266
```

```r
plot(co, dualaxis = FALSE, legend = "bottomright", xlab = "días (n)", main = "ASD -> alta")
```

![ASD → alta: segundo orden por estado previo frente al primer orden.](figuras/compare-asd-1.png)

## 4. Landmark Aalen–Johansen por historia (sin supuesto de Markov)

*Landmarks* en los días 2 a 10, agrupados, con 14 días de horizonte. Para cada estado actual se compara la historia
con el primer orden sin supuesto de Markov (`LMAJ`) y con el de Markov (`Markov AJ`).


```r
lm_asd <- LMAJ2(d, j = "ASD", t = 2:10, nsteps = 14, pool = TRUE, B = B, seed = 1)
lm_asd
```

```
#> <LMAJ2>  landmark Aalen-Johansen estimates from state 'ASD' at t =  2,  3,  4,  5,  6,  7,  8,  9, 10 (14 steps; landmarks pooled)
#>   history: state at the previous time, X_{t-1} = h
#>   pooled: ASD (1974), MV (105), NIV (1351), LMAJ (3430), Markov AJ (24154)
#>   200 bootstrap replicates, 95% percentile intervals; differences against 'LMAJ'
```

```r
plot(lm_asd, state = "Disch")
```

![Probabilidad de alta desde ASD según el estado del día anterior (landmarks 2-10 agrupados).](figuras/lmaj2-1.png)

```r
lm_niv <- LMAJ2(d, j = "NIV", t = 2:10, nsteps = 14, pool = TRUE, B = B, seed = 1)
lm_niv
```

```
#> <LMAJ2>  landmark Aalen-Johansen estimates from state 'NIV' at t =  2,  3,  4,  5,  6,  7,  8,  9, 10 (14 steps; landmarks pooled)
#>   history: state at the previous time, X_{t-1} = h
#>   pooled: Adm (591), NIV (6076), LMAJ (6667), Markov AJ (24154)
#>   200 bootstrap replicates, 95% percentile intervals; differences against 'LMAJ'
```

```r
subset(lm_niv$diff, step %in% c(1, 3, 7, 14) & state %in% c("MV", "ASD", "Death"))
```

```
#> # A tibble: 24 × 10
#>    group baseline landmark  step  time state       diff       se      lower      upper
#>    <chr> <chr>       <dbl> <int> <dbl> <chr>      <dbl>    <dbl>      <dbl>      <dbl>
#>  1 Adm   LMAJ           NA     1    NA MV     0.0109    0.00530   0.000175   0.0205   
#>  2 Adm   LMAJ           NA     1    NA ASD    0.0206    0.0159   -0.00845    0.0515   
#>  3 Adm   LMAJ           NA     1    NA Death -0.00547   0.00262  -0.00951    0.000586 
#>  4 Adm   LMAJ           NA     3    NA MV     0.0105    0.00707  -0.00403    0.0242   
#>  5 Adm   LMAJ           NA     3    NA ASD   -0.0255    0.0152   -0.0529     0.00583  
#>  6 Adm   LMAJ           NA     3    NA Death -0.00644   0.00520  -0.0162     0.00203  
#>  7 Adm   LMAJ           NA     7    NA MV     0.0108    0.00596  -0.00116    0.0211   
#>  8 Adm   LMAJ           NA     7    NA ASD    0.0234    0.0160   -0.00586    0.0544   
#>  9 Adm   LMAJ           NA     7    NA Death -0.00276   0.00797  -0.0173     0.0125   
#> 10 Adm   LMAJ           NA    14    NA MV     0.00226   0.00460  -0.00582    0.0120   
#> 11 Adm   LMAJ           NA    14    NA ASD    0.0101    0.0130   -0.0194     0.0353   
#> 12 Adm   LMAJ           NA    14    NA Death -0.00102   0.00963  -0.0218     0.0179   
#> 13 NIV   LMAJ           NA     1    NA MV    -0.00106   0.000516 -0.00195   -0.0000167
#> 14 NIV   LMAJ           NA     1    NA ASD   -0.00200   0.00157  -0.00483    0.000792 
#> 15 NIV   LMAJ           NA     1    NA Death  0.000532  0.000256 -0.0000578  0.000966 
#> 16 NIV   LMAJ           NA     3    NA MV    -0.00102   0.000688 -0.00225    0.000383 
#> 17 NIV   LMAJ           NA     3    NA ASD    0.00248   0.00147  -0.000603   0.00500  
#> 18 NIV   LMAJ           NA     3    NA Death  0.000626  0.000503 -0.000188   0.00152  
#> 19 NIV   LMAJ           NA     7    NA MV    -0.00105   0.000586 -0.00206    0.000111 
#> 20 NIV   LMAJ           NA     7    NA ASD   -0.00228   0.00156  -0.00532    0.000570 
#> 21 NIV   LMAJ           NA     7    NA Death  0.000269  0.000773 -0.00122    0.00170  
#> 22 NIV   LMAJ           NA    14    NA MV    -0.000220  0.000448 -0.00114    0.000590 
#> 23 NIV   LMAJ           NA    14    NA ASD   -0.000985  0.00127  -0.00333    0.00182  
#> 24 NIV   LMAJ           NA    14    NA Death  0.0000992 0.000937 -0.00176    0.00206
```

¿Importa **de dónde** se llega o solo **cuánto tiempo** se lleva en el estado? Entre los que acaban de llegar a ASD,
diferencia pareada (mismas réplicas bootstrap) entre los que venían de NIV y los que venían de MV:


```r
dif_par <- function(lm, g1, g2, estado, pasos) {
  pr <- lm$prob
  r1 <- which(pr$group == g1 & pr$state == estado & pr$step %in% pasos)
  r2 <- which(pr$group == g2 & pr$state == estado & pr$step %in% pasos)
  dd <- lm$boot[r1, , drop = FALSE] - lm$boot[r2, , drop = FALSE]
  tibble(step = pr$step[r1], estado = estado, diferencia = pr$estimate[r1] - pr$estimate[r2],
         lower = apply(dd, 1, quantile, 0.025, na.rm = TRUE), upper = apply(dd, 1, quantile, 0.975, na.rm = TRUE))
}
bind_rows(dif_par(lm_asd, "NIV", "MV", "Disch", c(1, 3, 7, 14)),
          dif_par(lm_asd, "NIV", "MV", "Death", c(1, 3, 7, 14)))
```

```
#> # A tibble: 8 × 5
#>    step estado diferencia    lower    upper
#>   <int> <chr>       <dbl>    <dbl>    <dbl>
#> 1     1 Disch     0.00173 -0.0826   0.0970 
#> 2     3 Disch     0.00804 -0.0775   0.0916 
#> 3     7 Disch     0.0108  -0.0588   0.0854 
#> 4    14 Disch     0.0703   0.00653  0.138  
#> 5     1 Death    -0.0190  -0.0469   0      
#> 6     3 Death    -0.0256  -0.0557  -0.00227
#> 7     7 Death    -0.0512  -0.0977  -0.0124 
#> 8    14 Death    -0.0666  -0.129   -0.0172
```

¿Depende la **duración** de una estancia del estado previo? Para cada transición desde un estado al que se llega
desde más de un sitio, test de Kruskal–Wallis de las duraciones (en días, sin discretizar) según el origen. En
los datos de demostración no puede haber diferencias (cada duración se sorteó entre todas las de su transición); en
los reales, una diferencia es otra fuente de dependencia de segundo orden, distinta de la del destino.


```r
ev2 <- ev |> group_by(pid) |> mutate(origen = lag(from), soj = Tstop - Tstart) |> ungroup() |> filter(!is.na(origen))
ev2 |> group_by(desde = lab[from], hacia = lab[to]) |> filter(n_distinct(origen) > 1) |>
  summarise(origenes = paste(lab[sort(unique(origen))], collapse = "/"), n = n(),
            medianas = paste(round(tapply(soj, origen, median), 1), collapse = "/"),
            p.kw = suppressWarnings(kruskal.test(soj, factor(origen))$p.value), .groups = "drop")
```

```
#> # A tibble: 4 × 6
#>   desde hacia origenes     n medianas  p.kw
#>   <chr> <chr> <chr>    <int> <chr>    <dbl>
#> 1 ASD   Death NIV/MV      54 12.5/7   0.323
#> 2 ASD   Disch NIV/MV    1816 1/1      0.100
#> 3 MV    ASD   Adm/NIV    183 5.3/5.5  0.729
#> 4 MV    Death Adm/NIV     94 11.2/9   0.335
```

## 5. Sensibilidad: unidad de medio día


```r
x05 <- estancias(ms, unidad = 0.5)
c(estancias_elevadas = attr(x05, "elevadas"))
```

```
#> estancias_elevadas 
#>                414
```

```r
d05 <- prep2(x05$panel, states = lab)
markov_test(d05, by = "state")
```

```
#> <markov_test>  Log-rank (time-stratified Mantel-Haenszel) test of the first-order Markov assumption
#>   H0 (per current state j): P(X_s = . | X_{s-1} = j) does not depend on the state at the previous time, X_{s-2} = h
#>   3 test(s); sorted by ascending p-value
#> 
#>    j K L df statistic p.value  p.adj
#>  ASD 3 3  4  212.6968  0.0000 0.0000
#>  NIV 2 4  3   11.5090  0.0093 0.0185
#>   MV 3 3  4    9.6547  0.0467 0.0467
```

## 6. Supermodelo landmark y covariables

Probabilidad de alta y de muerte a 14 días desde ASD y desde NIV, según el día del *landmark* (supermodelo,
`~ landmark`):


```r
nd <- data.frame(landmark = c(2, 6, 10))
sm <- lapply(c("ASD", "NIV"), \(j) LMAJ2(d, j = j, t = 2:10, nsteps = 14, pool = TRUE, B = 0,
                                       formula = ~ landmark, newdata = nd))
bind_rows(lapply(sm, \(s) s$prob |> filter(step == 14, state %in% c("Disch", "Death"), group != "Markov AJ") |>
  mutate(desde = s$j, landmark = nd$landmark[as.integer(profile)]) |>
  select(desde, group, landmark, state, estimate))) |>
  pivot_wider(names_from = landmark, names_prefix = "dia_", values_from = estimate)
```

```
#> # A tibble: 14 × 6
#>    desde group state  dia_2   dia_6  dia_10
#>    <chr> <chr> <chr>  <dbl>   <dbl>   <dbl>
#>  1 ASD   ASD   Disch 0.913  0.841   0.746  
#>  2 ASD   ASD   Death 0.0209 0.0355  0.0566 
#>  3 ASD   MV    Disch 0.868  0.858   0.841  
#>  4 ASD   MV    Death 0.0889 0.0749  0.0615 
#>  5 ASD   NIV   Disch 0.936  0.925   0.913  
#>  6 ASD   NIV   Death 0.0107 0.00931 0.00802
#>  7 ASD   LMAJ  Disch 0.944  0.873   0.766  
#>  8 ASD   LMAJ  Death 0.0146 0.0276  0.0472 
#>  9 NIV   Adm   Disch 0.688  0.727   0.761  
#> 10 NIV   Adm   Death 0.0890 0.0654  0.0534 
#> 11 NIV   NIV   Disch 0.750  0.704   0.653  
#> 12 NIV   NIV   Death 0.0653 0.0841  0.110  
#> 13 NIV   LMAJ  Disch 0.743  0.703   0.659  
#> 14 NIV   LMAJ  Death 0.0680 0.0840  0.107
```

Con las covariables del manuscrito (infección, edad, país), desde NIV y con el supermodelo:


```r
perfiles <- expand.grid(landmark = 4, resp_patho = c("Influenza", "COVID-19"), age = c(50, 75),
                        country_cat = c("HIC", "LMIC"))
lc <- LMAJ2(d, j = "NIV", t = 2:10, nsteps = 14, pool = TRUE, B = 0,
            formula = ~ landmark + resp_patho + age + country_cat, newdata = perfiles)
```

```
#> Warning: Some regression models of the landmark data did not converge or have very large coefficients
#> (probably separation: the covariates predict some moves perfectly), so their predictions are unreliable: Adm
#> ASD->Death. Use fewer covariates or a larger `min.events`.
```

```r
lc$prob |> filter(step == 14, state == "Death", group %in% c("Adm", "NIV", "LMAJ")) |>
  mutate(perfil = as.integer(profile)) |>
  left_join(mutate(perfiles, perfil = row_number()), by = "perfil") |>
  select(group, resp_patho, age, country_cat, estimate) |>
  pivot_wider(names_from = group, values_from = estimate)
```

```
#> # A tibble: 8 × 6
#>   resp_patho   age country_cat    Adm    NIV   LMAJ
#>   <fct>      <dbl> <fct>        <dbl>  <dbl>  <dbl>
#> 1 Influenza     50 HIC         0.0822 0.0678 0.0702
#> 2 COVID-19      50 HIC         0.0741 0.0668 0.0684
#> 3 Influenza     75 HIC         0.0834 0.0806 0.0818
#> 4 COVID-19      75 HIC         0.0748 0.0796 0.0807
#> 5 Influenza     50 LMIC        0.0768 0.0666 0.0690
#> 6 COVID-19      50 LMIC        0.0616 0.0655 0.0672
#> 7 Influenza     75 LMIC        0.0779 0.0806 0.0813
#> 8 COVID-19      75 LMIC        0.0617 0.0794 0.0801
```

## 7. Primer orden con *mstate* (comprobación)

Con `as_msdata()` y empates de Breslow, `mstate::probtrans()` debe dar exactamente el Aalen–Johansen de primer orden
de `LMAJ2()` sobre el mismo panel. Con datos diarios, `probtrans()` puede avisar de elementos diagonales negativos de
$I + dA$: en un día con muchos empates, el incremento de Breslow de las salidas de un estado puede superar 1. El
estimador de Aalen–Johansen discreto de `LMAJ2()` no tiene ese problema (usa proporciones), y las probabilidades
coinciden.


```r
msd <- as_msdata(d)
strata <- survival::strata
c0 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ strata(trans), data = msd, ties = "breslow")
lm6 <- LMAJ2(d, j = "NIV", t = 6, nsteps = 14, B = 0)
pt <- mstate::probtrans(mstate::msfit(c0, trans = attr(msd, "trans")), predt = 6)
```

```
#> Warning in mstate::probtrans(mstate::msfit(c0, trans = attr(msd, "trans")), : Warning! Negative diagonal elements of (I+dA); the estimate may not be meaningful.
#>                     Set argument method_pt to 'exp'
```

```r
k <- match("NIV", lab)
at <- vapply(6 + 1:14, function(tt) max(which(pt[[k]]$time <= tt)), integer(1))
all.equal(pt[[k]][at, paste0("pstate", match("Death", lab))],
          lm6$prob$estimate[lm6$prob$group == "Markov AJ" & lm6$prob$state == "Death"])
```

```
#> [1] TRUE
```

## 8. Qué mirar al ejecutarlo con los datos reales

1. **Test del orden (§2).** Informar el log-rank (estratificado por día). El LRT supone probabilidades constantes en
   el tiempo y rechaza de más cuando cambia la mezcla de historias. Comparar con las cinco transiciones del
   manuscrito.
2. **¿Estado previo o duración?** En cada estado, la historia $h = j$ («ya estaba ayer») frente a $h \neq j$ («acaba
   de llegar») mide sobre todo el efecto del primer día en el estado. La pregunta de segundo orden propiamente dicha es
   si importa *de dónde* se llega: comparar las historias de llegada entre sí (§4, diferencia pareada NIV frente a MV
   en ASD).
3. **Discretización (§1 y §5).** Las conclusiones no deben depender de la unidad de tiempo: comparar el día con el
   medio día.
4. **Supermodelo (§6).** Si el pronóstico cambia con el día del *landmark*, informar el supermodelo, no el agrupado
   simple.
5. **Covariables (§6).** Con datos sintéticos las covariables no tienen efecto (son independientes de las
   trayectorias); con los reales, comparar con los cocientes de riesgo del manuscrito.
