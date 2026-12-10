# Registro de implementación de `mstate2`

**Rama de trabajo:** `extensiones`, desarrollada en `claude/exciting-davinci-8l06v0`.
**Documento de referencia:** *PhD Research Plan* (J. P. Carmezim, junio de 2026): «Second-Order Markov Methods for Multistate Survival Analysis with Application to Acute Respiratory Infections».

Este documento registra cada cambio del paquete con cinco elementos:

1. qué compromiso del plan cumple;
2. el método, con sus fórmulas;
3. la justificación bibliográfica;
4. cómo se validó (tests y simulaciones reproducibles);
5. sus limitaciones.

Se actualiza cada vez que se añade o modifica algo. Las simulaciones están en `desarrollo/simulaciones/` y se ejecutan desde la raíz del paquete. La carpeta `desarrollo/` está en `.Rbuildignore`, así que no forma parte del paquete que se sube a CRAN.

---

## Índice

1. [Correspondencia entre el plan y el paquete](#1-correspondencia-entre-el-plan-y-el-paquete)
2. [Notación y definición de «historia»](#2-notación-y-definición-de-historia)
3. [Cambio 1: test log-rank del orden de Markov, estratificado por tiempo](#3-cambio-1-test-log-rank-del-orden-de-markov-estratificado-por-tiempo)
4. [Cambio 2: estimador landmark Aalen–Johansen por historia (`LMAJ2`)](#4-cambio-2-estimador-landmark-aalenjohansen-por-historia-lmaj2)
5. [Cambio 3: `prep2()` guarda todos los movimientos](#5-cambio-3-prep2-guarda-todos-los-movimientos)
6. [Cambio 4: `P2reg_all()` aplica `min.events` por destino](#6-cambio-4-p2reg_all-aplica-minevents-por-destino)
7. [Cambio 5: test Wald relegado y contrastes no duplicados](#7-cambio-5-test-wald-relegado-y-contrastes-no-duplicados)
8. [Cambio 6: `as_msdata()` y validación exacta frente a *mstate*; el problema de los empates](#8-cambio-6-as_msdata-y-validación-exacta-frente-a-mstate-el-problema-de-los-empates)
9. [Cambio 7: comparación externa con `mstate::MarkovTest()`](#9-cambio-7-comparación-externa-con-mstatemarkovtest)
10. [Cambio 8: `compare_order()` con bootstrap pareado y diferencias con IC](#10-cambio-8-compare_order-con-bootstrap-pareado-y-diferencias-con-ic)
11. [Cambio 9: los intervalos de evolución, cuantificados](#11-cambio-9-los-intervalos-de-evolución-cuantificados)
12. [Cambio 10: modelo multinomial en `P2reg()` y `P2reg_all()`](#12-cambio-10-modelo-multinomial-en-p2reg-y-p2reg_all)
13. [Cambio 11: `LMAJ2()` con varios *landmarks* y con covariables](#13-cambio-11-lmaj2-con-varios-landmarks-y-con-covariables)
14. [Cambio 12: supermodelo *landmark* (`landmark` y `step` en la fórmula de `LMAJ2()`)](#14-cambio-12-supermodelo-landmark-landmark-y-step-en-la-fórmula-de-lmaj2)
15. [Resultados con los datos reales de DIVINE](#15-resultados-con-los-datos-reales-de-divine)
16. [Obj. 2b: análisis de STRIVE, preparado y probado con los datos de demostración](#16-obj-2b-análisis-de-strive-preparado-y-probado-con-los-datos-de-demostración)
17. [Pendientes y próximos pasos](#17-pendientes-y-próximos-pasos)
18. [Historial de cambios](#18-historial-de-cambios)
19. [Referencias](#19-referencias)

---

## 1. Correspondencia entre el plan y el paquete

| Compromiso del plan | Sección del plan | Implementación en `mstate2` | Estado |
|---|---|---|---|
| Contrastar la propiedad de Markov **transición a transición** y cuantificar la evidencia en su contra | Obj. 2.1; §3.3.1 | `markov_test()`: test log-rank estratificado por tiempo (por defecto), razón de verosimilitudes (LRT) y Wald; p-valores ajustados por Holm | **Implementado** (cambios 1 y 5) |
| Agrupar a los pacientes en *j* según su **historia** (enfoque de Titman y Putter) | §3.3.1 | Historia = estado del día anterior, $X_{s-2}$, la del modelo de segundo orden (§2); `markov_test()`, `LMAJ2()` | **Implementado** (cambios 1–3) |
| Calcular el **landmark Aalen–Johansen** de $P_{hjk}(t,u)$ por separado para cada estado previo *h* | §3.3.1 | `LMAJ2()` | **Implementado** (cambio 2) |
| Ajustar modelos de segundo orden donde se rechace Markov | §3.3.2 | `P2est()`, `P2boot()`, `ckequations()` (ya existían) | Existente |
| Comparar segundo y primer orden con **diferencias absolutas e IC del 95%** | §3.3.2 | `LMAJ2()$diff` (no paramétrico, bootstrap pareado); `compare_order()` (atributo `diff`) y `divergence()` (modelo homogéneo) | **Implementado** (cambios 2 y 8) |
| Funciones de preparación de datos, estimación y visualización **con las convenciones de *mstate*** | Obj. 3; §3.4.1 | `msprep2()`, `probtrans2()`, `as_tmat()`, `as_msdata()`, `plot.*` | Existente; `as_msdata()` nuevo (cambio 6) |
| Validación 1: el estimador de segundo orden reproduce el de primer orden cuando se cumple Markov | §3.4.2 | Tests de `markov_test()` (no rechaza bajo primer orden) y de `LMAJ2()` (coincide con las proporciones empíricas y con Chapman–Kolmogorov) | **Implementado** |
| Validación externa frente a *mstate* | §3.4.2 | `as_msdata()` + `mstate::probtrans()`/`LMAJ()`: coincidencia exacta con empates de Breslow; `mstate::MarkovTest()` frente a `markov_test()` | **Implementado** (cambios 6 y 7) |
| Validación 2: reproducir Najera-Zuloaga *et al.* con DIVINE | §3.4.2 | `vignette("paper")` y `tests/DIVINE_reproduction.R` | **Hecho** (§15): la Tabla 2 se reproduce con los datos reales (0,2238/0,0255/0,1509/0,0184 frente a 0,224/0,025/0,151/0,018) |
| Validación 3: aplicación a STRIVE (Obj. 2b) | §3.4.2 | Informe reproducible `desarrollo/strive/obj2b_strive.Rmd` (§16) | Preparado y probado con los datos sintéticos de demostración; falta ejecutarlo con los reales (§17) |
| Obj. 2a: modelo de primer orden en STRIVE (Cox estratificado por transición, Schoenfeld, perfiles de riesgo, COVID-19 frente a gripe) | Obj. 2.2a; §3.2 | Fuera del paquete: *survival* + *mstate* y la aplicación Shiny `STRIVE-ShinyAPP`. Es el manuscrito «Risk of advanced respiratory support or death in hospitalized subjects with acute viral respiratory illness using multistate models» (Carmezim *et al.*, FLU 003 Plus, 4968 pacientes) | **Hecho** (manuscrito) |
| Covariables y cocientes de riesgo por transición | Obj. 2.2a; §3.2 | Primer orden: `survival::coxph` + *mstate*. Segundo orden: `P2reg()` y `P2reg_all()` (binario cloglog o multinomial) | Existente; corregido en el cambio 4; multinomial en el cambio 10 |
| Envío a CRAN, viñetas reproducibles | Obj. 3 | Viñetas regeneradas con DIVINE (§15); `R CMD check --as-cran` sin problemas del paquete | Preparado; falta subir la versión y enviar (§17) |

---

## 2. Notación y definición de «historia»

El paquete trabaja en **tiempo discreto**, con un panel con una fila por paciente y día (el formato de DIVINE). Se usa esta notación:

- $X_s$ es el estado en el tiempo $s$.
- $j$ es el estado actual ($X_{s-1}=j$).
- $\ell$ (o $k$) es el destino ($X_s=\ell$).
- $\tilde N_{hj\ell}(s)$ y $\tilde Y_{hj}(s-1)$ son los procesos de conteo de `prep2()`.

**Decisión (9 de diciembre de 2026):** la historia es, en todo el paquete, **el estado del día anterior**, que es la definición del modelo de segundo orden del artículo metodológico (Besalú y Gómez Melis, 2024; Najera-Zuloaga *et al.*, 2025):

$$P_{hj\ell} = P(X_s=\ell \mid X_{s-1}=j,\ X_{s-2}=h).$$

Con ella, los tests (`markov_test()`), los estimadores no paramétricos (`LMAJ2()`) y el modelo (`P2est()`, `ckequations()`, `P2reg()`) contrastan y estiman **la misma** dependencia, de modo que sus resultados son directamente comparables.

Hay que tenerlo presente al interpretar: un paciente que lleva varios días en $j$ tiene $h=j$, y uno que acaba de llegar tiene $h$ igual al estado de procedencia. La historia distingue, por tanto, «recién llegado desde $h$» frente a «ya estaba en $j$». En una versión anterior de esta rama se ofreció también la definición alternativa «estado desde el que se entró en $j$» (`history = "entry"`); se retiró por esta decisión.

---

## 3. Cambio 1: test log-rank del orden de Markov, estratificado por tiempo

**Funciones:** `markov_test(object, min.h = 2, method = c("logrank", "lrt", "wald"), by = c("transition", "state"), p.adjust = "holm")`.
**Archivos:** `R/markov_test.R`, `tests/testthat/test-markov-test.R`, `desarrollo/simulaciones/sim_markov_test.R`.

### 3.1 Motivación

Hasta ahora, la rama `extensiones` ofrecía dos tests del orden de Markov:

- el **LRT de Anderson y Goodman (1957)**, que agrega los conteos sobre todo el seguimiento;
- un **Wald (Q de Cochran)**.

Ambos suponen que la cadena es **homogénea en el tiempo**: comparan $\sum_s \tilde N_{hj\ell}(s) / \sum_s \tilde Y_{hj}(s-1)$ entre historias. En datos hospitalarios esto es poco realista, porque el riesgo diario de pasar a ventilación o de morir cambia con los días desde el ingreso. Además, la **composición de historias** también cambia con el tiempo: los «recién llegados» se concentran en los primeros días.

Cuando la probabilidad de transición depende de $s$ y la mezcla de historias también, comparar historias con datos agregados confunde el efecto del tiempo con el de la historia. Es una paradoja de Simpson, y produce **rechazos falsos de la propiedad de Markov**: en la simulación del §3.6, el LRT rechaza el 8% de las transiciones a un nivel nominal del 5%, con una cadena que sí es de primer orden.

El plan (§3.3.1) propone el enfoque de **Titman y Putter (2022)**: comparar, entre los pacientes que están en el mismo estado **en el mismo momento**, las transiciones observadas en cada grupo de historia con las esperadas bajo Markov, mediante estadísticos de tipo log-rank. El test log-rank estratificado por tiempo es la traducción directa de esa idea al tiempo discreto.

### 3.2 Método

Se fija un estado actual $j$; la historia $g$ de cada paciente es su estado en $s-2$ (§2). En cada tiempo $s$ se forma la tabla de contingencia historia × destino de los pacientes en riesgo en $j$ en $s-1$:

- $n_{g\ell}(s)$: pacientes con historia $g$ que pasan de $j$ a $\ell$ en $s$;
- $Y_g(s)=\sum_\ell n_{g\ell}(s)$: pacientes en riesgo con historia $g$;
- $D_\ell(s)=\sum_g n_{g\ell}(s)$ e $Y(s)=\sum_g Y_g(s)$: los totales.

Bajo $H_0$ (primer orden, **posiblemente no homogéneo**) se cumple $P(X_s=\ell\mid X_{s-1}=j,\ \text{historia}=g)=p_{j\ell}(s)$ para toda $g$. Condicionando a los márgenes de la tabla de cada $s$, los conteos siguen una distribución hipergeométrica multivariante. El estadístico es la suma, sobre los tiempos, de observados menos esperados:

$$U_{g\ell}=\sum_s\Big\{n_{g\ell}(s)-Y_g(s)\,\frac{D_\ell(s)}{Y(s)}\Big\}.$$

Su covarianza es la suma de las covarianzas hipergeométricas de cada tabla:

$$\operatorname{Cov}\{n_{g\ell}(s),n_{g'\ell'}(s)\}=\frac{Y_g(s)\{\delta_{gg'}Y(s)-Y_{g'}(s)\}\,D_\ell(s)\{\delta_{\ell\ell'}Y(s)-D_{\ell'}(s)\}}{Y(s)^2\{Y(s)-1\}}.$$

El estadístico global es $Q=U^\top V^- U$, donde $V^-$ es una inversa generalizada calculada por descomposición espectral. Asintóticamente, $Q\sim\chi^2_{\operatorname{rango}(V)}$.

- **`by = "state"`**: se usa la tabla completa $K\times L$. Es el **estadístico de Cochran–Mantel–Haenszel de asociación general**, estratificado por tiempo (Mantel y Haenszel, 1959; Landis, Heyman y Koch, 1978), con $(K-1)(L-1)$ grados de libertad.
- **`by = "transition"`**: para cada destino $\ell$ se colapsa la tabla a «$\ell$ frente al resto». Es el **test log-rank de $K$ muestras** del riesgo discreto $j\to\ell$ (Mantel, 1966), con $K-1$ grados de libertad.

`pooled` es la estimación de primer orden $\sum_s D_\ell(s)/\sum_s Y(s)$.

### 3.3 Justificación teórica

1. **Validez con pacientes que aportan a varios estratos.** Un mismo paciente puede estar en riesgo en $j$ durante varios días. Bajo $H_0$, el incremento $n_{g\ell}(s)-Y_g(s)D_\ell(s)/Y(s)$ tiene esperanza cero condicionada al pasado (la historia $g$ es *predecible*: está determinada en $s-1$). Por tanto, $U$ es una suma de diferencias de martingala, y sus varianzas condicionales se suman. Es el mismo argumento que valida el log-rank con conjuntos de riesgo dinámicos y con entrada tardía (Andersen *et al.*, 1993, cap. V). Por eso no hace falta un bootstrap por paciente.
2. **Por qué no un bootstrap salvaje (*wild bootstrap*), como Titman y Putter.** Titman y Putter (2022) trabajan en tiempo continuo, combinan estadísticos de varios tiempos *landmark* y usan un *wild bootstrap* para aproximar la distribución nula de esa combinación. En tiempo discreto, cada estrato temporal es una tabla con distribución condicional conocida (hipergeométrica), y la forma cuadrática de su suma tiene distribución $\chi^2$ asintótica directa.
3. **Diferencia con Titman y Putter.** Allí los grupos se definen en un tiempo *landmark* fijo y se siguen después. Aquí la historia de cada paciente se evalúa **en cada tiempo**, lo que es un agrupamiento dinámico. Las dos variantes contrastan la misma hipótesis nula: dado el estado actual, el pasado no aporta información.
4. **Por qué condicionar en el tiempo.** Al comparar historias *dentro* de cada $s$, el contraste es inmune a cualquier forma de dependencia temporal de $p_{j\ell}(s)$. Es la propiedad que justifica el test log-rank frente a comparar proporciones agregadas (Andersen *et al.*, 1993).

### 3.4 Limitación: hace falta solapamiento temporal

Solo informan los tiempos en los que **coexisten al menos dos historias** en riesgo en $j$. Un ejemplo es el modelo de juguete de los tests (`toy_fit()`), donde todos los pacientes entran en B el día 1: la historia «recién llegado desde A» solo existe en $s=2$ y la historia «ya estaba en B» solo en $s\ge3$. Ahí el efecto de la historia es **inseparable** del efecto del tiempo, y el test log-rank declara que no hay nada que contrastar.

Esto no es un fallo del test: sin suponer homogeneidad temporal, esos datos no pueden distinguir las dos hipótesis. En ese caso, el LRT (`method = "lrt"`) sí da un resultado, pero **apoyado en el supuesto de homogeneidad**. En datos reales con transiciones en días distintos (DIVINE, STRIVE) el solapamiento es la norma.

### 3.5 Validación numérica exacta

El estadístico de `markov_test(d, by = "state")` coincide hasta la precisión de máquina con `stats::mantelhaen.test(tabla, correct = FALSE)` aplicado a la tabla historia × destino × tiempo (test *«the log-rank test is the Cochran-Mantel-Haenszel test stratified by time»*).

### 3.6 Validación por simulación

Script: `desarrollo/simulaciones/sim_markov_test.R`. Diseño:

- 300 réplicas por escenario, con 300 pacientes por réplica.
- Estados A → B → C, con C absorbente y retorno B → A posible; horizonte de 15 días.
- Escenarios:
  1. primer orden homogéneo;
  2. primer orden **no homogéneo**: la salida B → C crece con el tiempo, $p(s)=0{,}05+0{,}03s$;
  3. segundo orden: el recién llegado a B sale menos hacia C.

Se muestran la proporción de contrastes con $p<0{,}05$ («por contraste») y la proporción de réplicas con algún rechazo tras el ajuste de Holm (FWER).

| Escenario | log-rank: por contraste | log-rank: FWER | LRT: por contraste | LRT: FWER | Wald: por contraste | Wald: FWER |
|---|---|---|---|---|---|---|
| 1. Primer orden homogéneo (nivel) | 0,045 | 0,037 | 0,052 | 0,050 | 0,056 | 0,067 |
| 2. Primer orden **no homogéneo** (nivel) | **0,037** | **0,013** | 0,081 | 0,107 | 0,097 | 0,130 |
| 3. Segundo orden (potencia) | 0,154 | 0,243 | 0,194 | 0,363 | 0,209* | 0,477* |

\* La «potencia» del Wald no es comparable, porque el test no mantiene el nivel.

El error Monte Carlo de una proporción cercana a 0,05 con 300 réplicas es $\approx0{,}013$.

**Lectura de los resultados:**

- El log-rank mantiene el nivel en los dos escenarios nulos. En el no homogéneo es conservador.
- El LRT es correcto si la cadena es homogénea, pero **se infla al doble cuando no lo es**.
- Cuando la homogeneidad es cierta, el LRT es más potente (FWER 0,36 frente a 0,24). Esa es la ventaja de añadir un supuesto que, si es cierto, aporta información.

### 3.7 Recomendación de uso

- **Por defecto, y para la tesis**, usar `markov_test(d)` (log-rank), que acepta directamente el objeto de `prep2()`.
- Usar `method = "lrt"` como análisis de sensibilidad, o cuando haya razones para suponer homogeneidad temporal, o cuando las historias no se solapen en el tiempo.
- Informar siempre de los p-valores ajustados por Holm (`p.adj`), porque se contrastan muchas transiciones a la vez (Holm, 1979).

---

## 4. Cambio 2: estimador landmark Aalen–Johansen por historia (`LMAJ2`)

**Funciones:** `LMAJ2(object, j, t, nsteps = 9, h = NULL, baseline = c("LMAJ", "Markov AJ"), B = 200, conf.level = 0.95, min.n = 5, seed = NULL)`, `plot.LMAJ2(x, state)`.
**Archivos:** `R/lmaj2.R`, `tests/testthat/test-lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2.R`.

### 4.1 Motivación

El plan (§3.3.1) propone calcular «*the landmark Aalen-Johansen estimator (Putter y Spitoni, 2018) of the conditional transition probability $P_{hjk}(t,u)$ … separately for each preceding state $h$*». En §3.3.2 añade la comparación con la estimación de primer orden, «*reporting absolute differences and 95% confidence intervals*».

Las predicciones a $n$ pasos del paquete (`ckequations()`) dependen de un **modelo**: cadena de segundo orden **homogénea**. Hacía falta un estimador **no paramétrico** que:

- no suponga homogeneidad;
- no suponga que la historia relevante es solo el estado previo;
- sirva a la vez de estimación propia y de **comprobación del modelo**.

### 4.2 Método

Se fija el tiempo *landmark* $t$ y el estado $j$. Sea $\mathcal L_h$ el conjunto de pacientes con $X_t=j$ y $X_{t-1}=h$. Para cada grupo se calcula el **estimador de Aalen–Johansen en tiempo discreto**:

$$\hat P(t,t+n)=\prod_{v=t+1}^{t+n}\hat T(v),\qquad \hat T_{ab}(v)=\frac{\#\{i\in\mathcal G:\ X_{i,v-1}=a,\ X_{i,v}=b\}}{\#\{i\in\mathcal G:\ X_{i,v-1}=a,\ X_{i,v}\ \text{observado}\}},$$

partiendo de una masa puntual en $j$. Las filas sin nadie en riesgo son la identidad. La función devuelve tres tipos de grupo $\mathcal G$:

| Grupo | Definición | Qué estima | Supuestos |
|---|---|---|---|
| cada historia $h$ | $\mathcal L_h$ | $P(X_{t+n}=k\mid X_t=j,\ h)$: segundo orden, no paramétrico | ninguno sobre Markov ni homogeneidad; censura independiente |
| `"LMAJ"` | todos los pacientes en $j$ en $t$ | $P(X_{t+n}=k\mid X_t=j)$: primer orden *landmark* | ídem (Putter y Spitoni, 2018) |
| `"Markov AJ"` | **todos** los pacientes en riesgo después de $t$ | lo mismo, **bajo Markov**: el estimador de `mstate::probtrans()` | primer orden de Markov (Aalen y Johansen, 1978) |

La **diferencia** entre cada historia y la referencia (`baseline`, por defecto `"LMAJ"`) es $\hat P_{hjk}(t,t+n)-\hat P_{jk}(t,t+n)$: el efecto absoluto de condicionar en la historia.

Los intervalos de confianza se obtienen con un **bootstrap por paciente**: se remuestrean pacientes completos y **todos los grupos se recalculan sobre el mismo remuestreo**. Ese bootstrap pareado tiene en cuenta que $\mathcal L_h\subset\mathcal L$, es decir, que el grupo de historia está incluido en la población de primer orden. Los intervalos son percentiles (Efron y Tibshirani, 1993; Davison y Hinkley, 1997).

### 4.3 Justificación

- **Validez sin Markov.** Aalen–Johansen aplicado a la población completa estima consistentemente las probabilidades de ocupación de estados aunque el proceso no sea de Markov, siempre que la censura sea independiente (Datta y Satten, 2001). Restringido a los pacientes en $j$ en $t$, estima las probabilidades de transición $P(X_u=k\mid X_t=j)$ sin suponer Markov: es el estimador *landmark* (Putter y Spitoni, 2018). Restringirlo además a una historia $h$ da la versión de segundo orden que pide el plan, que es también la que comparan Titman y Putter (2022).
- **Por qué dos referencias de primer orden.** La diferencia $h$ − `"LMAJ"` aísla el efecto de la historia entre los pacientes que están en $j$ en $t$. La diferencia $h$ − `"Markov AJ"` es la que vería quien ajustara un modelo de Markov de primer orden con *mstate*: incluye además cualquier otra violación de Markov, como la dependencia de la duración. Para la tesis, la primera responde a «¿importa la historia?» y la segunda a «¿cuánto se equivoca el modelo de primer orden habitual?».
- **Relación con el modelo de segundo orden.** Si el modelo homogéneo de segundo orden es correcto, las curvas de `LMAJ2()` deben coincidir con las de `ckequations()`. Compararlas es un diagnóstico del modelo.
- **Coincidencia exacta con *mstate*.** Con la codificación de `as_msdata()`, `mstate::probtrans()` y la construcción de `mstate::LMAJ()` dan exactamente los grupos `"Markov AJ"` y `"LMAJ"`, siempre que los empates se traten con Breslow (cambio 6).

### 4.4 Validación

- **Exacta:** sin censura, la estimación de un grupo coincide con la proporción empírica de sus pacientes en $k$ en $t+n$ (test *«LMAJ2 equals the empirical proportions without censoring»*). Las probabilidades de cada grupo suman 1.
- **Frente al modelo:** con 20 000 pacientes simulados de un modelo de segundo orden homogéneo, las estimaciones por historia coinciden con las verdaderas de Chapman–Kolmogorov (tolerancia 5%; en la práctica, 0,605 frente a 0,600 y 0,177 frente a 0,180).
- **Cobertura con censura** (`desarrollo/simulaciones/sim_lmaj2.R`; 200 réplicas, 500 pacientes, censura independiente geométrica, $B=200$; verdad obtenida de Chapman–Kolmogorov), para $P(X_{3+n}=C\mid X_3=B,\ h)$:

| | n=1 | n=2 | n=3 | n=4 |
|---|---|---|---|---|
| Cobertura, h = A | 0,955 | 0,955 | 0,920 | 0,910 |
| Cobertura, h = B | 0,950 | 0,955 | 0,930 | 0,940 |
| Sesgo, h = A | −0,002 | 0,003 | 0,002 | 0,001 |
| Sesgo, h = B | 0,004 | 0,000 | −0,001 | 0,000 |

Los estimadores son insesgados. La cobertura es nominal a corto plazo y algo baja (0,91–0,93) a 3–4 pasos en los grupos pequeños, algo conocido de los intervalos percentil con pocos pacientes en riesgo. Con muestras pequeñas conviene usar $B\ge1000$.

### 4.5 Limitaciones

- La varianza es mayor que la del modelo: solo se usan los pacientes del grupo en el *landmark*. Es el precio de no suponer nada.
- Varios *landmarks* y covariables: resueltos en el cambio 11 (§13).

---

## 5. Cambio 3: `prep2()` guarda todos los movimientos

**Archivo:** `R/prep2.R`. Nuevo componente `moves`, con una fila por paciente y movimiento de un paso y las columnas `id, h, j, l, s, d` más las covariables:

- `h` es el estado en $s-2$ y vale `NA` en el primer movimiento de cada paciente (no tiene historia completa);
- `d` es el tiempo que el paciente lleva en $j$ hasta $s-1$.

`triples` es ahora `moves` sin los primeros movimientos, y `pairs` se calcula a partir de `moves`. Los conteos $\tilde N$ e $\tilde Y$ no cambian. `P2est()` guarda además los conteos por tiempo (`N`), que necesita el test log-rank. Los nombres `id, time, state, h, j, l, s, d` están reservados y no pueden usarse como covariables.

**Por qué:** `LMAJ2()` necesita todos los movimientos, incluidos los primeros, para aplicar Aalen–Johansen con censura; `as_msdata()` los necesita para reconstruir las estancias.

**Validación:** test *«moves keep every one-step move, first moves included»*, con un panel construido a mano.

---

## 6. Cambio 4: `P2reg_all()` aplica `min.events` por destino

### 6.1 Problema detectado en la revisión

`min.events` contaba los movimientos **totales** de una historia $(h,j)$. Si había 5 o más, se ajustaba un modelo binario para **cada** destino, aunque alguno tuviera 1 o 2 eventos. En un ejemplo simulado, el modelo $(A,B)\to D$ (1 evento) dio un intercepto de −22 con un error estándar de 5788. Es **separación completa**: la máxima verosimilitud no existe y el algoritmo devuelve valores arbitrarios (Albert y Anderson, 1984). Esos coeficientes entraban sin aviso en `predict()` y en las predicciones a $n$ pasos.

### 6.2 Cambio

- `min.events` se aplica **a cada destino**: solo se ajusta el modelo $j\to\ell$ desde $(h,j)$ si hay al menos `min.events` movimientos hacia $\ell$.
- En la predicción, los destinos con menos eventos **conservan la probabilidad RPE** no paramétrica. La probabilidad de permanecer es $1-\sum_{\ell\ne j}$ (modelados + RPE), y se reescala si la suma pasa de 1.
- `pairs$kept_rpe` y `print()` indican qué destinos se mantienen en el RPE.

### 6.3 Justificación

Las reglas de eventos por variable se aplican **a cada modelo**, porque cada destino es una regresión binaria distinta (Peduzzi *et al.*, 1996; Vittinghoff y McCulloch, 2007). Mantener el RPE es coherente con lo que ya hacía la función con las historias poco informativas: no se modeliza lo que los datos no permiten estimar.

**Validación:** test *«P2reg_all applies min.events destination by destination»*. Con el ejemplo de la revisión, desaparecen los coeficientes con errores estándar de 5000.

---

## 7. Cambio 5: test Wald relegado y contrastes no duplicados

- **Método por defecto: `"logrank"`** (antes `"wald"`). En la revisión, con una cadena de primer orden homogénea (300 réplicas), el Wald rechazaba el 7,0% de las transiciones y la FWER con Holm llegaba al **16%**. La razón: con pesos binomiales estimados, el estadístico $Q$ de Cochran no sigue la $\chi^2$ en muestras moderadas (Hoaglin, 2016). Además, descarta las historias con $\hat p=0$ o $1$ (error estándar nulo), que suelen ser las más informativas: en un caso de 50% frente a 0% el Wald no hacía **ningún** contraste, mientras que el LRT daba $p<10^{-15}$. Se mantiene solo como referencia y la documentación lo advierte.
- **Contrastes duplicados.** Si desde $j$ solo hay dos destinos (por ejemplo, permanecer o salir a $\ell$), los contrastes de $j\to j$ y $j\to\ell$ son **el mismo test**. Antes aparecían dos filas idénticas y el ajuste de Holm lo penalizaba dos veces. Ahora se informa una sola vez, la del movimiento de salida.

---

## 8. Cambio 6: `as_msdata()` y validación exacta frente a *mstate*; el problema de los empates

**Función:** `as_msdata(object, tmat = NULL)`. **Archivos:** `R/convert.R`, `tests/testthat/test-lmaj2.R`, `desarrollo/simulaciones/sim_ties.R`.

### 8.1 Motivación

El plan (Obj. 3) pide funciones compatibles con *mstate* (de Wreede, Fiocco y Putter, 2011). Además, para validar `LMAJ2()` hacía falta comprobarlo frente a la implementación de referencia del estimador *landmark* (`mstate::LMAJ()`, de los propios autores del método).

### 8.2 Método

`as_msdata()` convierte el panel diario en un objeto `msdata` (una fila por paciente, estancia y transición posible, con `Tstart, Tstop, status`):

- el estado del día $t$ ocupa el intervalo $[t, t+1)$;
- cada racha de días consecutivos en el mismo estado es una estancia, que termina el día del estado siguiente (`status = 1` en la transición realizada y 0 en las demás);
- si no se observa ningún estado posterior (censura), la estancia termina en el último día observado más 0,5: la salida ocurre después del último día visto y antes del siguiente, que no se observó;
- `tmat` por defecto es `as_tmat(object)`; si se da otro, se comprueba que todos los movimientos observados estén permitidos.

Con esta codificación, los saltos del estimador de Nelson–Aalen se producen en los tiempos enteros, con los mismos pacientes en riesgo que en el modelo discreto. Por tanto, el estimador de Aalen–Johansen en tiempo continuo se reduce al producto de matrices empíricas de un paso que calcula `LMAJ2()`.

### 8.3 Validación exacta

Test *«as_msdata() + mstate reproduce the Markov and landmark AJ of LMAJ2 exactly (Breslow ties)»*, con 1500 pacientes y censura geométrica:

- `mstate::probtrans()` sobre un modelo de Cox nulo estratificado por transición, con `ties = "breslow"`, reproduce el grupo `"Markov AJ"` con diferencias menores que $10^{-10}$;
- la construcción de `mstate::LMAJ()` (`xsect()` + `cutLMms()` + Cox nulo + `msfit()` + `probtrans()`) con `ties = "breslow"` reproduce el grupo `"LMAJ"` con la misma precisión.

### 8.4 Hallazgo: los empates de Efron sesgan *mstate* con datos diarios

`survival::coxph()` usa por defecto la corrección de Efron para los empates, y **`mstate::LMAJ()` la fija internamente** (no admite otra). Con datos diarios casi todas las transiciones están empatadas. La corrección de Efron reparte cada grupo de $d$ eventos empatados como si ocurrieran secuencialmente, con conjuntos de riesgo decrecientes, y produce incrementos del riesgo acumulado **mayores** que el estimador de Nelson–Aalen, que es el que corresponde a eventos simultáneos en tiempo discreto (Breslow, 1974; Therneau y Grambsch, 2000, §3.3). El resultado es un sesgo sistemático hacia probabilidades de transición más altas.

Simulación reproducible (`desarrollo/simulaciones/sim_ties.R`; 2000 pacientes sin censura; $P(X_{3+n}=C\mid X_3=B)$):

| | n=1 | n=2 | n=3 | n=4 |
|---|---|---|---|---|
| Proporción empírica | 0,303 | 0,477 | 0,584 | 0,676 |
| `LMAJ2()`, grupo `"LMAJ"` | 0,303 | 0,477 | 0,584 | 0,676 |
| *mstate*, *landmark* con Breslow | 0,303 | 0,477 | 0,584 | 0,676 |
| *mstate*, *landmark* con Efron (= `mstate::LMAJ()`) | **0,360** | **0,541** | **0,646** | **0,735** |
| `LMAJ2()`, grupo `"Markov AJ"` | 0,303 | 0,471 | 0,591 | 0,669 |
| `mstate::probtrans()` con Breslow | 0,303 | 0,471 | 0,591 | 0,669 |
| `mstate::probtrans()` con Efron | **0,360** | **0,534** | **0,654** | **0,727** |

Con Efron, la probabilidad se sobreestima en unos 6 puntos porcentuales en cada horizonte.

**Recomendación para la tesis (DIVINE y STRIVE):** en cualquier análisis de primer orden con *mstate* sobre datos diarios, ajustar los modelos de Cox con `ties = "breslow"`, y no usar `mstate::LMAJ()` tal cual; usar `LMAJ2()` o reproducir su construcción con Breslow (como en el test). Este punto merece mencionarse en el artículo de software, porque afecta a cualquier usuario de *mstate* con datos en días.

---

## 9. Cambio 7: comparación externa con `mstate::MarkovTest()`

**Archivo:** `desarrollo/simulaciones/sim_vs_MarkovTest.R`.

### 9.1 Diseño

`mstate::MarkovTest()` implementa los tests de Titman y Putter (2022) en tiempo continuo: en cada tiempo *landmark* de una malla agrupa a los pacientes según el estado ocupado en ese momento, compara transiciones observadas y esperadas con estadísticos de tipo log-rank y obtiene la distribución nula con un *wild bootstrap*. Se aplica a los mismos datos convertidos con `as_msdata()` y se compara con `markov_test()` (log-rank y LRT) para la transición B → C:

- 200 réplicas por escenario, 300 pacientes, horizonte de 15 días, los escenarios 1–3 del §3.6 y uno de segundo orden con efecto mayor;
- `MarkovTest()` con la malla de *landmarks* $\{1{,}5, 2{,}5, \dots, 13{,}5\}$ y $B = 200$; se usa su estadístico combinado (`p_ch_stat_wb`).

### 9.2 Resultados

Proporción de réplicas con $p < 0{,}05$:

| Escenario | `markov_test()` log-rank | `markov_test()` LRT | `mstate::MarkovTest()` |
|---|---|---|---|
| 1. Primer orden homogéneo (nivel) | 0,045 | 0,050 | 0,040 |
| 2. Primer orden **no homogéneo** (nivel) | **0,030** | **0,160** | 0,000 |
| 3. Segundo orden, efecto moderado (potencia) | 0,440 | 0,550* | 0,065 |
| 4. Segundo orden, efecto grande (potencia) | 1,000 | 1,000* | 0,350 |

\* La potencia del LRT solo es comparable cuando la cadena es homogénea, como en estos dos escenarios; en el escenario 2 el LRT no mantiene el nivel.

El error Monte Carlo de una proporción cercana a 0,05 con 200 réplicas es $\approx0{,}015$.

### 9.3 Lectura

- **Nivel.** Los tres tests mantienen el nivel con una cadena homogénea. Con una cadena de primer orden **no homogénea**, el LRT rechaza el 16% de las veces (tres veces el nivel nominal), como en el §3.6. El log-rank (0,030) y `MarkovTest()` (0,000) no lo hacen; `MarkovTest()` es muy conservador en ese escenario.
- **Potencia.** Frente a una alternativa de segundo orden, el log-rank discreto es mucho más potente que `MarkovTest()` (0,44 frente a 0,065 con efecto moderado; 1,00 frente a 0,35 con efecto grande).
- **Por qué la diferencia de potencia.** Los dos tests no contrastan exactamente la misma alternativa. `MarkovTest()` agrupa a los pacientes por el estado que ocupaban en cada tiempo *landmark* y busca **cualquier** dependencia del pasado. `markov_test()` agrupa por el estado del día anterior, que es justo la alternativa de segundo orden simulada. En estos escenarios el efecto se concentra en el primer día tras llegar a B, y la agrupación por *landmark* lo diluye entre pacientes que llegaron en momentos distintos. Además, `MarkovTest()` trabaja en tiempo continuo, mientras que aquí casi todos los tiempos están empatados. Por eso esta comparación **no demuestra que `MarkovTest()` sea peor en general**: muestra que, cuando la pregunta es la del modelo de segundo orden y los datos son diarios, el test específico es mucho más eficiente sin perder el control del error de tipo I.
- **Consecuencia para la tesis.** El log-rank estratificado por tiempo es la traducción discreta adecuada de la idea de Titman y Putter (2022) para la pregunta del plan. `MarkovTest()` puede informarse como análisis complementario y más general (otras formas de no-Markovianidad), pero cabe esperar que rechace menos.

---

## 10. Cambio 8: `compare_order()` con bootstrap pareado y diferencias con IC

**Archivos:** `R/compare_order.R`, `tests/testthat/test-compare-order.R`.

Antes, la curva de primer orden de `compare_order()` llevaba intervalos de Wald (errores estándar bootstrap y aproximación normal) y las de segundo orden, intervalos percentiles o de evolución: dos construcciones distintas en el mismo gráfico. Ahora, cuando `x` es un ajuste `P2boot` y `pt = P1est(x)`:

- la curva de primer orden usa también **intervalos percentiles** de los mismos remuestreos de pacientes;
- el atributo `diff` contiene, para cada historia y paso, la **diferencia pareada** $\hat P_{hj\ell}(1,n) - \hat P^{(1)}_{j\ell}(1,n)$ con su intervalo percentil (`h, n, diff, lower, upper`).

**Por qué:** es lo que pide el plan en §3.3.2 («*absolute differences and 95% confidence intervals*»), ahora también para el modelo homogéneo. Como las dos curvas se calculan sobre los mismos remuestreos, la diferencia tiene en cuenta su correlación; comparar si dos intervalos se solapan es más conservador (Schenker y Gentleman, 2001).

**Validación:** test *«compare_order uses percentile intervals for a P1est baseline and gives paired differences»*: las bandas coinciden con los cuantiles de las curvas de los remuestreos y la diferencia, con la de las estimaciones puntuales.

---

## 11. Cambio 9: los intervalos de evolución, cuantificados

**Archivos:** documentación de `ckequations()`, `compare2()` y `overlap_step()`; viñetas; `desarrollo/simulaciones/sim_evolution.R`.

Los intervalos de evolución del artículo propagan las matrices de límites inferiores y superiores de un paso con Chapman–Kolmogorov. Equivalen a suponer que **todas** las probabilidades están a la vez en su extremo, de modo que no son intervalos de confianza de la probabilidad a $n$ pasos. Simulación (3 estados, 150 pacientes, 200 réplicas; verdad obtenida con Chapman–Kolmogorov sobre el tensor verdadero; $P(X_{n+1}=C\mid X_1=B, X_0=A)$):

| | n=1 | n=2 | n=3 | n=4 | n=5 | n=6 | n=7 | n=8 |
|---|---|---|---|---|---|---|---|---|
| Cobertura, evolución | 0,955 | 1,000 | 1,000 | 1,000 | 1,000 | 1,000 | 1,000 | 1,000 |
| Cobertura, bootstrap (`P2boot`) | 0,945 | 0,955 | 0,945 | 0,940 | 0,945 | 0,945 | 0,940 | 0,940 |
| Anchura, evolución | 0,122 | 0,238 | 0,341 | 0,447 | 0,554 | 0,652 | 0,683 | 0,668 |
| Anchura, bootstrap | 0,119 | 0,116 | 0,124 | 0,130 | 0,134 | 0,136 | 0,136 | 0,134 |

**Lectura:** a un paso, los dos intervalos son equivalentes. A partir de dos pasos, los de evolución cubren siempre y son entre 2 y 5 veces más anchos; los bootstrap mantienen la cobertura nominal. En consecuencia, `overlap_step()` con intervalos de evolución **subestima cuánto tiempo importa la historia**.

**Cambio:** la documentación de las tres funciones y las dos viñetas lo explican con estas cifras y recomiendan pasar un ajuste `P2boot` para inferencia. No se ha cambiado el valor por defecto de `compare2()` para no alterar la reproducción del artículo (`vignette("paper")`).

---

## 12. Cambio 10: modelo multinomial en `P2reg()` y `P2reg_all()`

**Argumento:** `model = c("binary", "multinomial")` en `P2reg()` y `P2reg_all()`. **Archivos:** `R/P2reg.R`, `tests/testthat/test-P2reg.R`.

### 12.1 Motivación

Los modelos binarios por destino (cloglog) se ajustan por separado, y nada garantiza que las probabilidades predichas de los movimientos sumen como máximo 1. `predict.P2reg_all()` las reescalaba con un aviso, pero es un parche.

### 12.2 Método

Para cada historia $(h,j)$, el estado siguiente entre «permanecer en $j$» (categoría de referencia) y los movimientos modelados sigue un **logit multinomial de categoría de referencia**:

$$P_{hj\ell}(Z)=\frac{\exp(\alpha_{hj\ell}+\beta_{hj\ell}^\top Z)}{1+\sum_{k\neq j}\exp(\alpha_{hjk}+\beta_{hjk}^\top Z)},\qquad \ell\neq j.$$

- $e^{\beta}$ es un **cociente de riesgos relativos** (RRR): multiplica la *odds* de pasar a $\ell$ en lugar de permanecer. `summary()` lo etiqueta `RRR`.
- **Ajuste:** Newton–Raphson sobre la log-verosimilitud exacta. El *score* del movimiento $k$ es $X^\top(y_k-p_k)$ y el bloque $(k,m)$ de la información es $X^\top\operatorname{diag}\{p_k(\mathbb 1[k=m]-p_m)\}X$ (Agresti, 2013, §8.1). Incluye reducción del paso si la verosimilitud no aumenta. Las columnas no estimables en el conjunto de riesgo se eliminan y se informan, como hace `glm()`. La separación (cuasi)completa se detecta por falta de convergencia o coeficientes enormes y se avisa.
- **Errores estándar robustos** (`cluster = TRUE`): sándwich por paciente $V\big(\sum_i U_iU_i^\top\big)V$, con $U_i$ la suma de los *scores* del paciente, $V$ la inversa de la información y el factor de muestra pequeña de `sandwich::vcovCL(type = "HC1")`, $\frac{G}{G-1}\frac{n-1}{n-p}$ (Zeileis, Köll y Graham, 2020).
- **Destinos poco frecuentes.** Si se da `l`, las filas que van a otros destinos se excluyen: el modelo es condicional a no ir allí. En `P2reg_all()`, los destinos con menos de `min.events` movimientos conservan su probabilidad RPE $r$, y los movimientos modelados se multiplican por $1-\sum r$. Así la fila siempre suma 1 y no hace falta reescalar.

### 12.3 Justificación

El logit multinomial es el modelo estándar para una respuesta categórica con más de dos valores (Agresti, 2013) y, en tiempo discreto, modela conjuntamente los riesgos competitivos (Tutz y Schmid, 2016, cap. 8). Los modelos cloglog binarios siguen siendo la opción por defecto, porque sus coeficientes se interpretan como cocientes de riesgos (Prentice y Gloeckler, 1978), que es lo que pide el Obj. 2.2a. El multinomial es preferible para **predecir**: garantiza un tensor de probabilidades válido.

### 12.4 Validación

- Con `formula = ~1`, `P2reg(model = "multinomial")` y `P2reg_all(model = "multinomial")` reproducen el RPE de `P2est()` con un error menor que $10^{-10}$, también cuando hay destinos mantenidos en el RPE.
- Coeficientes y errores estándar idénticos a los de `nnet::multinom()` (Venables y Ripley, 2002), con tolerancia $10^{-4}$, limitada por la convergencia de `nnet`. El ajuste propio converge en unas 5 iteraciones.
- Con dos categorías, el multinomial es una regresión logística: los errores estándar robustos coinciden con `sandwich::vcovCL(glm(...), cluster = id, type = "HC1")` hasta $10^{-7}$.
- Las predicciones con covariables suman 1 en todas las filas sin necesidad de reescalar.

---

## 13. Cambio 11: `LMAJ2()` con varios *landmarks* y con covariables

**Argumentos nuevos:** `LMAJ2(..., pool = FALSE, formula = NULL, newdata = NULL, min.events = 5)`; `t` admite un vector. **Archivos:** `R/lmaj2.R`, `tests/testthat/test-lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2_pool.R`, `desarrollo/simulaciones/sim_lmaj2_cov.R`.

### 13.1 Motivación

Era la limitación principal del §4.5: el estimador *landmark* usa solo los pacientes que están en $j$ en el tiempo $t$, de modo que su varianza es grande; y el plan (Obj. 2.2a) pide además ajustar por covariables. La extensión natural de ambas cosas es la de Hoff *et al.* (2019) para covariables y el apilamiento de *landmarks* de van Houwelingen (2007).

> **Nota sobre las fuentes.** En esta sesión no se pudo acceder al texto de Hoff *et al.* (2019): la red del contenedor no permite Springer, PMC ni doi.org. Lo que se implementa se justifica abajo por sí mismo (argumento de Datta y Satten aplicado dentro del submuestreo *landmark*), y en la documentación se atribuye a Hoff *et al.* solo la idea general: ajustar modelos de regresión en el submuestreo *landmark* y combinarlos en probabilidades de transición. **Conviene comprobar con el artículo** qué estimadores proponen exactamente, para citarlo con precisión en la tesis.

### 13.2 Varios *landmarks*

Sea $\{t_1,\dots,t_L\}$ un conjunto de tiempos *landmark*.

- **`pool = FALSE`** (por defecto). Se estima cada *landmark* por separado, como antes, pero con los **mismos remuestreos bootstrap** para todos, de modo que las estimaciones de distintos *landmarks* son comparables de forma pareada. `prob` y `diff` tienen una columna `landmark`.
- **`pool = TRUE`**. Se apilan los conjuntos *landmark* en la escala del tiempo desde el *landmark*, $n = s - t_m$. Para cada grupo $\mathcal G$ (historia $h$, `"LMAJ"` o `"Markov AJ"`) los conteos de transición a $n$ pasos se suman sobre los *landmarks*,

$$\hat T_{ab}(n)=\frac{\sum_m \#\{i\in\mathcal G_m:\ X_{i,t_m+n-1}=a,\ X_{i,t_m+n}=b\}}{\sum_m \#\{i\in\mathcal G_m:\ X_{i,t_m+n-1}=a,\ X_{i,t_m+n}\ \text{observado}\}},\qquad \hat P(n)=\prod_{u=1}^{n}\hat T(u),$$

y se calcula un único estimador de Aalen–Johansen. Es el conjunto de datos *landmark* apilado (*stacked*) de van Houwelingen (2007). Estima $P(X_{t+n}=k\mid X_t=j, X_{t-1}=h)$ promediada sobre los *landmarks*, ponderada por los pacientes en riesgo, y es consistente para el valor común si esta probabilidad no cambia con $t$ en el rango de *landmarks* usado. Un paciente que está en $j$ en varios *landmarks* contribuye una vez por *landmark*. Esas contribuciones están correlacionadas, y el bootstrap por paciente lo tiene en cuenta porque remuestrea al paciente entero.

**Cuándo usarlo.** Cuando interese la predicción «desde que el paciente está en $j$ con historia $h$», sin importar el día exacto, en una ventana de días en la que el pronóstico cambie poco. Si se sospecha que cambia con $t$, conviene estimar los *landmarks* por separado (`pool = FALSE`) y compararlos.

**Validación.**

- Exacta: un *landmark* dentro de una llamada con varios da exactamente lo mismo que la llamada con ese único *landmark*, y `pool = TRUE` con un solo *landmark* da la estimación sin agrupar.
- Simulación (`sim_lmaj2_pool.R`; 200 réplicas, 400 pacientes, censura geométrica independiente, $B = 100$; cadena de segundo orden homogénea, así que la verdad no depende de $t$). Se compara un *landmark* ($t = 3$) con cinco agrupados ($t = 2,\dots,6$), para $P(X_{t+n}=C\mid X_t=B, X_{t-1}=h)$:

| Celda | Verdad | Cobertura, 1 *landmark* | Cobertura, agrupado | Sesgo, 1 *landmark* | Sesgo, agrupado | Anchura, 1 *landmark* | Anchura, agrupado |
|---|---|---|---|---|---|---|---|
| h=A, n=1 | 0,400 | 0,940 | 0,935 | −0,003 | −0,004 | 0,262 | 0,132 |
| h=A, n=2 | 0,520 | 0,930 | 0,930 | −0,005 | −0,003 | 0,271 | 0,138 |
| h=A, n=3 | 0,616 | 0,960 | 0,945 | −0,008 | −0,005 | 0,272 | 0,137 |
| h=A, n=4 | 0,693 | 0,945 | 0,945 | −0,011 | −0,005 | 0,264 | 0,134 |
| h=B, n=1 | 0,200 | 0,930 | 0,935 | −0,006 | −0,002 | 0,154 | 0,073 |
| h=B, n=2 | 0,360 | 0,925 | 0,920 | −0,004 | −0,003 | 0,190 | 0,116 |
| h=B, n=3 | 0,488 | 0,900 | 0,945 | −0,003 | −0,003 | 0,203 | 0,142 |
| h=B, n=4 | 0,590 | 0,910 | 0,945 | −0,005 | −0,002 | 0,208 | 0,156 |

  **Lectura:** el agrupado mantiene la cobertura (0,92–0,945) y reduce la anchura de los intervalos **a la mitad** aproximadamente. Los dos son prácticamente insesgados.

### 13.3 Covariables

Para un vector de covariables basales $Z$ y unos perfiles (`newdata`), dentro de cada grupo $\mathcal G$ y para cada estado $a$ ocupado tras el *landmark*, el estado siguiente de los pacientes en riesgo en $a$ en el paso $n$ sigue un logit multinomial

$$P(X_{t+n}=c\mid X_{t+n-1}=a,\ Z)=\frac{\exp\{\alpha_{ac}(n)+Z^\top\beta_{ac}\}}{\sum_{c'\in\mathcal O_a(n)}\exp\{\alpha_{ac'}(n)+Z^\top\beta_{ac'}\}},\qquad \beta_{aa}=0,$$

donde:

- $\alpha_{ac}(n)$ es una **línea base libre para cada paso**, la contrapartida discreta del riesgo basal no paramétrico de un modelo de Cox;
- $\mathcal O_a(n)$ es el conjunto de destinos observados desde $a$ en el paso $n$. Los demás tienen probabilidad 0, igual que el estimador de Nelson–Aalen no pone masa donde no hay eventos. Así se evita la separación trivial de los pasos sin eventos;
- los efectos $\beta_{ac}$ son comunes a los pasos, con «permanecer» como referencia.

Las matrices de un paso predichas para cada perfil se multiplican como en Aalen–Johansen:

$$\hat P(t,t+n\mid Z)=\prod_{u=1}^{n}\hat T(u\mid Z).$$

**Ajuste.** Newton–Raphson ponderado, escrito como un logit condicional con conjuntos de elección (McFadden, 1974). Con $D_c$ el diseño del predictor lineal del destino $c$:

- el *score* es $\sum_c D_c^\top\{w(y_c-p_c)\}$;
- la información es $\sum_c D_c^\top\operatorname{diag}(wp_c)D_c-\bar D^\top\operatorname{diag}(w)\bar D$, con $\bar D=\sum_c p_cD_c$.

Los pesos $w$ son los recuentos bootstrap: cada réplica reajusta los modelos.

**Reglas para muestras pequeñas.**

- Solo se estiman efectos de covariables para los destinos con al menos `min.events` movimientos en el grupo. Los demás tienen $\beta=0$, solo línea base, como hace `P2reg_all()` (§6).
- Las covariables constantes en un grupo no son estimables allí. Se eliminan y se informan en `notes` y en `print()`, por ejemplo una covariable que solo toma un valor entre los pacientes de una historia.
- La separación (cuasi)completa se detecta (coeficientes con $|\beta|>15$ o falta de convergencia) y se avisa indicando el grupo y la transición.

**Justificación.**

1. **Sin covariables es exactamente el estimador anterior.** Sin efectos $\beta$, el estimador de máxima verosimilitud de $\alpha_{ac}(n)$ da las proporciones empíricas de cada paso, que son las matrices del Aalen–Johansen discreto. Por tanto, `formula = ~1` reproduce `LMAJ2()` sin covariables (verificado hasta $10^{-10}$).
2. **Validez sin Markov.** Los modelos son **parcialmente condicionales**: condicionan en el estado del paso anterior y en $Z$, pero no en el resto del pasado. Datta y Satten (2001) muestran que, sin covariables, el producto de las matrices de transición *marginales* (no condicionadas al pasado) estima correctamente las probabilidades de ocupación aunque el proceso no sea de Markov. Dentro del submuestreo *landmark*, eso da las probabilidades de transición desde $(t, j, h)$ (Putter y Spitoni, 2018). El mismo argumento, aplicado condicionalmente a $Z$, requiere que el modelo de las probabilidades de transición parcialmente condicionales dado $Z$ esté **bien especificado**. Es el precio de usar un modelo para incluir covariables continuas.
3. **Por qué logit multinomial y no Cox.** En tiempo discreto, con muchos empates, el modelo de Cox sufre el problema del §8.4. El logit multinomial con línea base por paso es la contrapartida discreta natural (Tutz y Schmid, 2016) y garantiza que cada fila predicha sea una distribución de probabilidad.
4. **Alternativa sin modelo para covariables categóricas:** estratificar, aplicando `LMAJ2()` a `prep2()` del subconjunto de cada nivel.

**Validación.**

- Exacta: `formula = ~1` coincide con el estimador sin covariables; las probabilidades de cada perfil, grupo y paso suman 1.
- Con un modelo verdadero de la clase (cadena de segundo orden en la que $Z$ actúa sobre el logit de B → C con el mismo efecto en cada paso), con 8000 pacientes las estimaciones coinciden con las verdaderas de Chapman–Kolmogorov para $z=-1, 0, 1$ (diferencia máxima 0,015).
- Cobertura (`sim_lmaj2_cov.R`; 200 réplicas, 600 pacientes, censura independiente, $B = 100$; resultados en `res_lmaj2_cov_n600.rds`):

| Celda | Verdad | Cobertura | Sesgo | Anchura |
|---|---|---|---|---|
| z=-1 h=A n=1 | 0,268 | 0,920 | −0,0076 | 0,255 |
| z=-1 h=A n=2 | 0,598 | 0,930 | −0,0135 | 0,336 |
| z=-1 h=A n=3 | 0,780 | 0,900 | −0,0049 | 0,296 |
| z=-1 h=A n=4 | 0,879 | 0,905 | −0,0010 | 0,224 |
| z=-1 h=B n=1 | 0,452 | 0,955 | −0,0107 | 0,259 |
| z=-1 h=B n=2 | 0,699 | 0,930 | −0,0088 | 0,261 |
| z=-1 h=B n=3 | 0,835 | 0,930 | −0,0027 | 0,216 |
| z=-1 h=B n=4 | 0,910 | 0,910 | 0,0029 | 0,162 |
| z=0 h=A n=1 | 0,400 | 0,885 | −0,0081 | 0,230 |
| z=0 h=A n=2 | 0,760 | 0,905 | −0,0083 | 0,207 |
| z=0 h=A n=3 | 0,904 | 0,900 | −0,0019 | 0,138 |
| z=0 h=A n=4 | 0,962 | 0,870 | −0,0017 | 0,083 |
| z=0 h=B n=1 | 0,600 | 0,930 | −0,0030 | 0,205 |
| z=0 h=B n=2 | 0,840 | 0,910 | −0,0005 | 0,154 |
| z=0 h=B n=3 | 0,936 | 0,920 | 0,0007 | 0,096 |
| z=0 h=B n=4 | 0,974 | 0,900 | 0,0006 | 0,057 |
| z=1 h=A n=1 | 0,548 | 0,910 | −0,0048 | 0,299 |
| z=1 h=A n=2 | 0,879 | 0,900 | −0,0081 | 0,184 |
| z=1 h=A n=3 | 0,968 | 0,880 | −0,0041 | 0,086 |
| z=1 h=A n=4 | 0,991 | 0,885 | −0,0032 | 0,042 |
| z=1 h=B n=1 | 0,732 | 0,910 | 0,0009 | 0,238 |
| z=1 h=B n=2 | 0,928 | 0,880 | −0,0018 | 0,127 |
| z=1 h=B n=3 | 0,981 | 0,900 | −0,0023 | 0,059 |
| z=1 h=B n=4 | 0,995 | 0,905 | −0,0017 | 0,028 |

  **Lectura:** el estimador es prácticamente insesgado (sesgo absoluto medio 0,004, máximo 0,014), pero los intervalos percentiles cubren algo menos de lo nominal: 0,87–0,955, media 0,907. Las causas probables son el tamaño pequeño de los grupos de historia (con 600 pacientes, unos pocos cientos en B en $t = 3$), las probabilidades cercanas a 1 en los pasos largos (donde los intervalos percentiles de una proporción son conocidamente cortos) y el uso de solo $B = 100$ réplicas, que hace inestable el cuantil del 2,5%.

  **Comprobación con más pacientes** (`N_SUBJ=1500 B_BOOT=200 R_REPS=100`): la cobertura media sube a **0,94** (intervalo 0,90–0,97 entre celdas; el error Monte Carlo con 100 réplicas es $\approx0{,}022$) y el sesgo absoluto medio baja a 0,003. La subcobertura con 600 pacientes es, por tanto, un efecto de muestra pequeña y no un sesgo del método. **Recomendación:** con historias de pocos cientos de pacientes, usar $B\ge 500$ y presentar los intervalos como aproximados; agrupar *landmarks* (`pool = TRUE`) aumenta el tamaño efectivo y es la forma más directa de mejorarlos.

### 13.4 Limitaciones

- Las covariables deben ser **basales** (constantes en el tiempo). Las dependientes del tiempo requerirían modelarlas conjuntamente.
- Con covariables, el estimador depende de que el modelo parcialmente condicional esté bien especificado: efectos comunes a los pasos y lineales en el logit. Se puede relajar con términos en la fórmula (por ejemplo `~ z + I(z^2)`) y, desde el cambio 12 (§14), con interacciones con el paso (`~ z * step`).
- Con historias pequeñas y covariables, aparecen fácilmente covariables constantes y separación. La función lo avisa, pero la solución es reducir la fórmula o agrupar *landmarks*.
- Agrupar *landmarks* y covariables a la vez es posible, pero supone que tanto la línea base como los efectos son comunes a los *landmarks*. El tiempo *landmark* como covariable (el «supermodelo» de van Houwelingen, 2007) se añade en el cambio 12 (§14).

## 14. Cambio 12: supermodelo *landmark* (`landmark` y `step` en la fórmula de `LMAJ2()`)

**Argumentos:** sin argumentos nuevos; la `formula` de `LMAJ2()` admite dos variables especiales, `landmark` y `step`. **Archivos:** `R/lmaj2.R`, `tests/testthat/test-lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2_super.R`.

### 14.1 Motivación

Agrupar *landmarks* (`pool = TRUE`, §13.2) solo es consistente si $P(X_{t+n}=k\mid X_t=j, X_{t-1}=h)$ no cambia con el día *landmark* $t$. En una UCI esto es dudoso: el pronóstico de un paciente que sigue con soporte el día 8 no es el del que lo está el día 3. Estimar cada *landmark* por separado evita el supuesto, pero pierde la precisión del agrupado. La solución clásica es el **supermodelo *landmark*** de van Houwelingen (2007; van Houwelingen y Putter, 2012, cap. 7): se ajusta un único modelo a los datos apilados con el tiempo *landmark* $t_m$ como covariable, de modo que la predicción puede cambiar suavemente con $t_m$ sin estimar cada *landmark* por separado.

La misma construcción resuelve la otra limitación del §13.4: los efectos de las covariables eran comunes a todos los pasos. Con el paso desde el *landmark* como variable, las interacciones `z:step` dan efectos que cambian con el tiempo (los «efectos dependientes del tiempo» del supermodelo).

### 14.2 Definición

En el conjunto apilado, la fila de un paciente en el paso $n$ desde el *landmark* $t_m$ tiene dos variables nuevas: `landmark` $= t_m$ y `step` $= n$. El modelo de cada grupo y estado de partida es el del §13.3,

$$P(X_{t_m+n}=c\mid X_{t_m+n-1}=a,\ Z,\ t_m)=\frac{\exp\{\alpha_{ac}(n)+x(Z,t_m,n)^\top\beta_{ac}\}}{\sum_{c'}\exp\{\alpha_{ac'}(n)+x(Z,t_m,n)^\top\beta_{ac'}\}},$$

donde $x(Z,t_m,n)$ es la fila del diseño de la fórmula. Las reglas son:

- **`landmark`** solo se admite con `pool = TRUE` y varios *landmarks* (con uno solo es constante y no identificable). `newdata` debe dar los tiempos *landmark* para los que se predice; la columna `time` de `prob` es entonces el *landmark* del perfil más el paso. Admite cualquier función: `~ landmark`, `~ landmark + I(landmark^2)`, `~ splines::ns(landmark, 2)`. Para las bases de *splines* la predicción usa los nodos de los datos (se reutilizan los `predvars` del `model.frame`).
- **`step`** se admite siempre. Los términos que dependen **solo** del paso son redundantes con la línea base $\alpha_{ac}(n)$, que ya es libre para cada paso; se eliminan sin aviso. Las interacciones (`~ z * step`, `~ z + z:log(step)`) son estimables. `newdata` no debe contener `step`: cada perfil se predice en todos los pasos, con el diseño evaluado en cada paso (internamente, una matriz perfiles × pasos × columnas).
- Los nombres `landmark` y `step` quedan reservados: si una covariable del objeto se llama así, se pide renombrarla.

**Identificabilidad.** Antes, las columnas no estimables se detectaban como «constantes en el grupo». Ahora se usa una descomposición QR con pivotaje del diseño ponderado $[\,\mathbf 1\{n=1\},\dots,\mathbf 1\{n=N\},\ X\,]$ (indicadoras de paso primero): una columna de $X$ que queda fuera del rango es constante, función del paso o colineal con otras, y se elimina (efecto 0) en ese grupo y estado de partida. Se informa en `notes` con `issue = "not estimable"` (antes `"constant"`), salvo los términos que solo dependen del paso.

**Por qué un efecto lineal del calendario está bien especificado con `~ landmark`.** Si la log-odds de un movimiento cambia linealmente con el día de calendario $u=t_m+n$, $\eta=q+\gamma u$, entonces $\gamma u=\gamma t_m+\gamma n$. La parte $\gamma n$ la absorbe $\alpha_{ac}(n)$, y queda $\gamma t_m$, que es exactamente `~ landmark`. Un efecto no lineal del calendario necesitaría `~ splines::ns(landmark, k)` o la interacción `landmark:step`.

**Validez.** Es el mismo argumento del §13.3: el producto de las matrices predichas estima $P(X_{t+n}=k\mid X_t=j,X_{t-1}=h,Z)$ sin el supuesto de Markov si los modelos parcialmente condicionales están bien especificados. Ahora también se admite que dependan del día *landmark*, lo que relaja el supuesto que justificaba el agrupado.

### 14.3 Validación

- **Exacta.** `~ step` da exactamente lo mismo que `~ 1` (el término lo absorbe la línea base y no genera notas). Todos los perfiles dan distribuciones de probabilidad en cada paso, también con `~ landmark * step`.
- **Test** (`test-lmaj2.R`; 4000 pacientes, $\gamma=0{,}3$). El supermodelo evaluado en $t=5$ recupera la verdad con error máximo menor que 0,04; el agrupado sin covariable tiene un sesgo medio absoluto al menos 0,02 mayor. Un *landmark* anterior da menos riesgo, como debe ser.
- **Simulación** (`sim_lmaj2_super.R`). Cadena de segundo orden no homogénea: $A\to B$ con probabilidad 0,3; $\operatorname{logit}P(B\to C\mid X_{u-2}=h)=q_h+\gamma(u-5)$, con $P=0{,}35$ si $h=A$ y $0{,}20$ si $h=B$ en $u=5$. Censura geométrica (0,06) a partir del día 3. 600 pacientes, $B=100$, 200 réplicas. Objetivo: $P(X_{5+n}=C\mid X_5=B, X_4=h)$, $n=1,\dots,4$. La verdad se obtiene por propagación exacta en pares. Se comparan: un *landmark* ($t=5$); *landmarks* $2,\dots,8$ agrupados sin covariable; y el supermodelo `~ landmark` evaluado en `landmark = 5`.

**Con efecto del calendario** ($\gamma=0{,}15$; `res_lmaj2_super_g0.15.rds`):

| Celda | Verdad | Cob. 1 *lm* | Cob. agrupado | Cob. supermodelo | Sesgo 1 *lm* | Sesgo agrupado | Sesgo supermodelo | Anchura 1 *lm* | Anchura agrupado | Anchura supermodelo |
|---|---|---|---|---|---|---|---|---|---|---|
| h=A, n=1 | 0,385 | 0,940 | **0,485** | 0,970 | 0,002 | **−0,048** | 0,002 | 0,310 | 0,095 | 0,119 |
| h=A, n=2 | 0,540 | 0,935 | **0,335** | 0,955 | 0,002 | **−0,062** | 0,003 | 0,316 | 0,101 | 0,130 |
| h=A, n=3 | 0,670 | 0,935 | **0,250** | 0,940 | 0,003 | **−0,068** | 0,004 | 0,305 | 0,102 | 0,129 |
| h=A, n=4 | 0,773 | 0,910 | **0,230** | 0,915 | 0,002 | **−0,067** | 0,004 | 0,275 | 0,096 | 0,115 |
| h=B, n=1 | 0,225 | 0,910 | 0,915 | 0,910 | 0,001 | −0,002 | 0,002 | 0,115 | 0,045 | 0,049 |
| h=B, n=2 | 0,421 | 0,905 | 0,950 | 0,925 | 0,006 | −0,006 | 0,004 | 0,139 | 0,071 | 0,079 |
| h=B, n=3 | 0,584 | 0,915 | 0,920 | 0,940 | 0,006 | −0,010 | 0,005 | 0,141 | 0,084 | 0,095 |
| h=B, n=4 | 0,714 | 0,930 | 0,895 | 0,945 | 0,003 | −0,013 | 0,004 | 0,133 | 0,086 | 0,098 |

**Sin efecto del calendario** ($\gamma=0$, cadena homogénea; `res_lmaj2_super_g0.rds`):

| Celda | Verdad | Cob. 1 *lm* | Cob. agrupado | Cob. supermodelo | Sesgo 1 *lm* | Sesgo agrupado | Sesgo supermodelo | Anchura 1 *lm* | Anchura agrupado | Anchura supermodelo |
|---|---|---|---|---|---|---|---|---|---|---|
| h=A, n=1 | 0,350 | 0,930 | 0,910 | 0,940 | 0,000 | −0,004 | −0,004 | 0,306 | 0,096 | 0,116 |
| h=A, n=2 | 0,480 | 0,920 | 0,960 | 0,935 | −0,005 | −0,003 | −0,003 | 0,324 | 0,103 | 0,129 |
| h=A, n=3 | 0,584 | 0,900 | 0,940 | 0,935 | −0,003 | 0,001 | 0,001 | 0,324 | 0,102 | 0,134 |
| h=A, n=4 | 0,667 | 0,920 | 0,930 | 0,905 | 0,002 | 0,001 | 0,001 | 0,314 | 0,099 | 0,132 |
| h=B, n=1 | 0,200 | 0,920 | 0,940 | 0,940 | 0,002 | 0,002 | 0,002 | 0,116 | 0,048 | 0,048 |
| h=B, n=2 | 0,360 | 0,910 | 0,900 | 0,910 | 0,006 | 0,003 | 0,003 | 0,143 | 0,077 | 0,078 |
| h=B, n=3 | 0,488 | 0,930 | 0,915 | 0,930 | 0,003 | 0,004 | 0,003 | 0,151 | 0,095 | 0,097 |
| h=B, n=4 | 0,590 | 0,950 | 0,920 | 0,920 | 0,001 | 0,003 | 0,003 | 0,150 | 0,105 | 0,107 |

  **Lectura.**

  - Cuando el pronóstico cambia con el día, el agrupado simple está **sesgado** (hasta −0,07) y su cobertura se hunde hasta 0,23 en la historia $h=A$. El sesgo es mayor en $h=A$ porque las llegadas desde $A$ se concentran en los *landmarks* tempranos, de menor riesgo: el promedio ponderado por los pacientes en riesgo se aleja del día 5. Es exactamente el riesgo que el §13.2 advertía.
  - El supermodelo corrige el sesgo (máximo 0,005), recupera la cobertura nominal (0,91–0,97) y mantiene la mayor parte de la ganancia de precisión: sus intervalos son un 15–30% más anchos que los del agrupado, pero entre un 30% y un 60% más estrechos que los de un solo *landmark*.
  - Sin efecto del calendario, el supermodelo apenas cuesta: es insesgado, con anchuras similares a las del agrupado en $h=B$ y algo mayores en $h=A$.

  **Recomendación:** con varios *landmarks*, usar por defecto el supermodelo `~ landmark` (o una forma flexible) en lugar del agrupado simple. Reservar `pool = TRUE` sin covariable para ventanas de días en las que se haya comprobado que el pronóstico es estable.

### 14.4 Limitaciones

- El supermodelo supone que el efecto del día *landmark* tiene la forma indicada en la fórmula (lineal por defecto). Conviene comprobarlo comparando con las estimaciones por *landmark* separadas (`pool = FALSE`), o con una forma más flexible (`ns(landmark, 2)`).
- Solo usa el *landmark* como covariable de los modelos de transición; no es el supermodelo de Cox de van Houwelingen (2007) para un único evento, sino su análogo en tiempo discreto para probabilidades de transición multiestado.
- Las interacciones con `step` multiplican los parámetros por estado de partida; con historias pequeñas aparece fácilmente separación (se avisa).

---

## 15. Resultados con los datos reales de DIVINE

**Datos:** `MSM_Data.RData` del proyecto DIVINE (<https://github.com/bruigtp/DIVINE/tree/main/msm_data>): 2076 pacientes hospitalizados con COVID-19, un registro por paciente con los días en cada estado. No se incluye en el paquete. Las viñetas se regeneraron con `MSTATE2_DIVINE_DATA=/ruta/MSM_Data.RData Rscript vignettes/precompile.R` (unos 25 minutos, por el bootstrap).

### 15.1 Reproducción del artículo de métodos (validación 2 del plan)

`tests/DIVINE_reproduction.R` y `vignette("paper")` reproducen la Tabla 2 de Najera-Zuloaga, Besalú y Gómez Melis (2025):

| Probabilidad | Publicada | `mstate2` |
|---|---|---|
| NSP → SP → NIMV | 0,224 | 0,2238 |
| SP → SP → NIMV | 0,025 | 0,0255 |
| NSP → SP → IMV | 0,151 | 0,1509 |
| SP → SP → IMV | 0,018 | 0,0184 |

Las bandas de evolución se solapan por primera vez en el paso 5 (SP → NIMV) y en el paso 7 (SP → IMV), el «quinto día» y «entre el sexto y el séptimo día» del artículo.

### 15.2 Validación externa frente a *mstate* con datos reales

Con `as_msdata()` y un Cox nulo con empates de Breslow, `mstate::probtrans()` da exactamente (`all.equal` = `TRUE`) el Aalen–Johansen de primer orden de `LMAJ2()` desde SP en el día 5, en los 14 pasos. Es la comprobación del §8, ahora con DIVINE en lugar de datos simulados.

### 15.3 Test del orden de Markov

Por estado actual (`by = "state"`), el test log-rank estratificado por día rechaza el primer orden en SP, Recov y NIMV (p ajustada por Holm ≤ 0,0005), pero no en IMV (p = 0,37). Una vez en ventilación invasiva, el estado del día anterior no cambia el pronóstico del día siguiente. El LRT llega a la misma conclusión por estado.

Por transición, los dos tests discrepan en algunos casos:

| Transición | Log-rank, p ajustada | LRT, p ajustada |
|---|---|---|
| SP → Recov | 0,061 | < 0,0001 |
| SP → Death | 0,061 | 0,67 |
| NIMV → NIMV | 1,00 | 0,44 |

La discrepancia en SP → Recov es la que predice el §3: el LRT supone probabilidades constantes en el tiempo, y la mezcla de historias en SP cambia con el día de seguimiento. Por eso el test que se recomienda informar es el log-rank, que no depende de ese supuesto.

### 15.4 `LMAJ2()` con covariables y supermodelo

- **Covariable `ingreso_SP`** (ingreso directo en neumonía grave), *landmark* en el día 5:
  - En la historia SP, el estado al ingreso apenas cambia la probabilidad de muerte a 14 días (8,3% frente a 8,9%).
  - En la historia NSP, todos ingresaron en NSP, así que la covariable no es estimable. `notes` lo indica y los dos perfiles dan la misma estimación.
  - Hay separación solo en el Aalen–Johansen de primer orden, en el movimiento NIMV → Death, y la función lo avisa.
- **Supermodelo** (`t = 3:9`, `pool = TRUE`, `~ landmark`): probabilidad de muerte a 14 días.

| Historia | *Landmark* día 3 | Día 6 | Día 9 |
|---|---|---|---|
| SP (ya en SP el día anterior) | 9,7% | 6,1% | 3,8% |
| NSP (recién llegado a SP) | 8,8% | 13,2% | 16,5% |
| Todos los de SP (`LMAJ`) | 9,6% | 6,5% | 4,2% |

  El pronóstico cambia claramente con el día *landmark*, y en sentido opuesto según la historia: los que llevan tiempo en SP mejoran, mientras que los recién llegados empeoran (con intervalos amplios). Un agrupado simple de *landmarks* mezclaría esas tendencias. Es justo la situación del §14, en la que el agrupado simple estaba sesgado y el supermodelo no.

### 15.5 Relación con el primer artículo (STRIVE / FLU 003 Plus)

El manuscrito del Obj. 2a («Risk of advanced respiratory support or death in hospitalized subjects with acute viral respiratory illness using multistate models», 4968 pacientes, seis estados y once transiciones) usó `mstate::MarkovTest()`, el test de Titman y Putter. Encontró violaciones del primer orden en cinco transiciones:

- NIV/HFNC → MV/ECMO;
- NIV/HFNC → retirada del soporte avanzado;
- MV/ECMO → retirada del soporte avanzado;
- MV/ECMO → muerte;
- retirada del soporte avanzado → alta.

Estas cinco transiciones son el punto de partida del Obj. 2b (§16).

---

## 16. Obj. 2b: análisis de STRIVE, preparado y probado con los datos de demostración

**Archivos:** `desarrollo/strive/obj2b_strive.Rmd` (informe reproducible) y su salida `obj2b_strive.md` + `figuras/` con los datos de demostración. Se ejecuta desde `desarrollo/strive` con `STRIVE_DATA=/ruta/shiny_data.RData Rscript -e 'knitr::knit("obj2b_strive.Rmd")'`. El fichero debe contener `data_msm_mod`, el objeto `msdata` de la aplicación Shiny. En este contenedor hace falta además `LC_ALL=C.UTF-8` para los acentos.

### 16.1 Los datos de demostración

`shiny_data_demo.RData` del repositorio `STRIVE-ShinyAPP` se generó a partir de los datos reales con `generate_synthetic_data.R` (semilla 42), así:

1. **Camino:** se conserva el de cada paciente real (qué estados visitó y en qué orden).
2. **Duraciones:** cada una se sustituye por otra elegida al azar entre todas las duraciones reales del mismo tipo de transición ($j \to \ell$), de forma independiente en cada visita. Los tiempos de entrada se reconstruyen sumándolas.
3. **Covariables:** cada paciente sintético recibe un perfil al azar, obtenido por remuestreo marginal independiente de cada variable.

Qué implica para el análisis de orden:

| Propiedad | En la demo | Comprobación |
|---|---|---|
| Recuentos de cada transición y frecuencia de cada camino | Real | 1906 a NIV/HFNC, 277 a MV/ECMO, 275 muertes, como el manuscrito |
| Dependencia del **destino** respecto del estado previo (cadena de saltos) | Real | ASD → muerte: 12% si se llegó desde MV y 1,9% desde NIV |
| Forma de la distribución de cada duración $j \to \ell$ (p. ej. muchas estancias en ASD < 1 día) | Real | — |
| Dependencia de la **duración** respecto del estado previo | Eliminada | ASD → alta: misma distribución desde NIV y desde MV (Kruskal–Wallis p = 0,10) |
| Correlación entre duraciones sucesivas de un paciente (fragilidad) y calendario real | Eliminados | Correlación entre la estancia en el ingreso y la de NIV: 0,035 |
| Efectos de las covariables | Eliminados | Edad: HR 1,0001 por año (en el modelo real, +48% de muerte desde NIV/HFNC por cada 5 años) |

Así que, en la demo, la dependencia de segundo orden que puede aparecer viene de dos fuentes reales:

- el destino depende de dónde se llega;
- la forma no geométrica de las duraciones produce un efecto del primer día en el estado ($h = j$ frente a $h \neq j$).

Lo que no puede aparecer es la dependencia de la duración respecto de la historia, ni la que viene de la fragilidad o del calendario. Las violaciones del manuscrito en MV → ASD y MV → muerte, que la demo no reproduce, podrían venir justamente de ahí. El informe incluye la comprobación de las duraciones según el origen (§4 del informe), que con los datos reales distingue las dos fuentes.

### 16.2 Discretización

Los tiempos tienen fracciones de día. Un 21% de las estancias en el ingreso y un 38% de las de ASD duran menos de un día. Si se redondean las fechas de entrada con `msprep2()` sobre el `msdata`, 1099 estados caen en el mismo día que el siguiente y aparecen 430 transiciones imposibles (Adm → ASD, NIV → Disch, MV → Disch).

Como todas las trayectorias siguen el orden Adm → NIV → MV → ASD → (Disch | Death), el informe pasa los datos al formato de estancias, como DIVINE, y **cada estado visitado ocupa al menos una unidad**: la estancia se redondea con `rnd()` y, si queda en 0, se eleva a 1. Con esto:

- se conservan las 9018 transiciones y sus recuentos exactos, sin incidencias;
- se alargan 1058 estancias cortas (con unidad de medio día, 414).

Es la misma decisión que DIVINE, donde las estancias de medio día se redondeaban a un día. La razón es que el orden de Markov depende de la secuencia de estados, y perder estados inventa transiciones. La sensibilidad se comprueba repitiendo el test con medios días.

### 16.3 Resultados con los datos de demostración (solo para comprobar el análisis)

**Test log-rank por estado.**

| Estado | Unidad = 1 día | Unidad = medio día |
|---|---|---|
| ASD | p < 0,0001 | p < 0,0001 |
| NIV | p = 0,074 | p = 0,019 |
| MV | p = 0,35 | p = 0,047 |

(p ajustadas por Holm.)

**Las cinco transiciones del manuscrito** (p ajustadas):

| Transición | Log-rank | LRT |
|---|---|---|
| NIV → MV | 0,20 | < 0,0001 |
| NIV → ASD | 0,49 | 0,0005 |
| MV → ASD | 1 | 1 |
| MV → muerte | 1 | 1 |
| ASD → alta | < 0,0001 | < 0,0001 |

El LRT vuelve a rechazar donde el log-rank no lo hace, como en DIVINE (§15.3).

**¿Estado previo o duración?** En cada estado actual, la historia $h = j$ («ya estaba ayer») frente a $h \neq j$ («primer día en $j$») mezcla el efecto de segundo orden con el de la duración en el estado. Por eso el informe compara también las historias de llegada entre sí. Entre los que acaban de llegar a ASD, los que venían de NIV tienen, a 14 días, 6,7 puntos menos de probabilidad de muerte que los que venían de MV (IC 95% bootstrap pareado: 1,7 a 12,9) y 7,0 puntos más de alta (0,7 a 13,8). Esta sí es una dependencia del *estado previo*, no de la duración. Además, en la demo procede de los caminos reales (§16.1), así que es esperable que se mantenga con los datos reales; el curso temporal sí es sintético.

**Qué es fiable de la demo.** El rechazo en ASD combina las dos fuentes reales (destino según el origen y estancias muy cortas en ASD), así que es esperable que se mantenga. Los resultados límite en NIV y MV, y todo lo que depende del calendario o de las covariables, solo se podrán valorar con los datos reales.

**Supermodelo.** Desde ASD, el pronóstico de los que ya llevaban tiempo en ASD empeora con el día del *landmark*: el alta a 14 días baja del 91% (día 2) al 75% (día 10). El de los recién llegados desde NIV o MV es estable. La mezcla (`LMAJ`) cambia mucho con el día, así que el agrupado simple no es adecuado.

**Comprobación con *mstate*.** `as_msdata()` + `probtrans()` con empates de Breslow coincide exactamente con el Aalen–Johansen de primer orden de `LMAJ2()`. `probtrans()` avisa de elementos diagonales negativos de $I + dA$ porque hay muchos empates en un mismo día; el estimador discreto de `LMAJ2()` no tiene ese problema.

### 16.4 Cambio en el paquete

`plot.msm2pred()` admite `legend = "bottomright"` (o cualquier posición de `legend()`), además de `TRUE`/`FALSE`. La leyenda fija arriba a la derecha tapaba las curvas que suben hacia 1.

### 16.5 Paso siguiente

Ejecutar el informe con los datos reales y revisar los puntos del §8 del informe. Con los resultados aprobados, el informe se convierte en la segunda viñeta que promete el plan (en inglés, precalculada como las de DIVINE, y sin distribuir los datos).

---

## 17. Pendientes y próximos pasos

Ordenados por prioridad para la tesis:

1. **Ejecutar el Obj. 2b con los datos reales de STRIVE** (§16): `STRIVE_DATA=/ruta/shiny_data.RData Rscript -e 'knitr::knit("obj2b_strive.Rmd")'` desde `desarrollo/strive`. El informe ya está probado con los datos de demostración. Después, convertirlo en la segunda viñeta.
2. **Envío a CRAN.** Preparación hecha el 2026-12-10:
   - todas las funciones exportadas tienen `\value` y ejemplos ejecutables (se añadieron a `plot.LMAJ2()`, `plot.probtrans2()`, `predict.P2reg_all()` y `plot.msm2pred()`);
   - el campo `Description` cita los dos artículos de los métodos con DOI, como pide CRAN;
   - `Language: en-GB`, y `inst/WORDLIST` deja el corrector ortográfico sin errores (`spelling::spell_check_package()`);
   - `cran-comments.md` contiene el borrador del mensaje de envío;
   - se corrigieron los nombres con acentos del `Rd` del paquete, que salían como `<U+00E3>` porque la documentación se había generado sin *locale* UTF-8. Hay que generar siempre con `LC_ALL=C.UTF-8 Rscript -e 'devtools::document()'`.

   `R CMD check --as-cran` (con viñetas, sin manual PDF, `LC_ALL=C.UTF-8`) da 0 ERROR, 1 WARNING y 2 NOTE, todos del entorno o esperables:
   - el WARNING: falta `qpdf`;
   - NOTE 1: no hay red para verificar la hora;
   - NOTE 2: la versión de desarrollo, `0.1.0.9000`.

   Queda en manos del autor:
   - subir la versión (p. ej. 0.2.0);
   - pasar win-builder y `rhub::rhub_check()` y anotar los resultados en `cran-comments.md`;
   - revisar el comentario `"creator of the package"` de J. Najera-Zuloaga en `Authors@R`. En CRAN «creator» es el rol `cre` (el mantenedor), que tiene J. Carmezim, y ese comentario puede confundir al revisor.
3. **Comprobar el método de Hoff *et al.* (2019)** con el artículo y ajustar la cita (§13.1). La red del contenedor no permite acceder a la editorial.
4. Valorar si `compare2()` debe usar intervalos bootstrap por defecto (§11). Ahora no se cambia para no alterar la reproducción del artículo.
5. Fuera del código: la colaboración con H. Putter (*mstate*), los manuscritos 2 y 3, y la tesis.

---

## 18. Historial de cambios

| Fecha | Cambio | Archivos principales |
|---|---|---|
| 2026-12-09 | Test log-rank estratificado por tiempo (por defecto), sin contrastes duplicados | `R/markov_test.R` |
| 2026-12-09 | `LMAJ2()` y `plot.LMAJ2()` | `R/lmaj2.R` |
| 2026-12-09 | `prep2()$moves`; `P2est()$N` | `R/prep2.R`, `R/P2est.R` |
| 2026-12-09 | `P2reg_all()`: `min.events` por destino | `R/P2reg.R` |
| 2026-12-09 | Tests (430 superados) y simulaciones de validación | `tests/testthat/`, `desarrollo/simulaciones/` |
| 2026-12-09 | Historia = estado del día anterior en todo el paquete; se retira `history = "entry"` | `R/markov_test.R`, `R/lmaj2.R`, `R/prep2.R` |
| 2026-12-09 | `as_msdata()`; validación exacta frente a `mstate::probtrans()`/`LMAJ()`; hallazgo de los empates de Efron | `R/convert.R`, `desarrollo/simulaciones/sim_ties.R` |
| 2026-12-09 | Comparación con `mstate::MarkovTest()` | `desarrollo/simulaciones/sim_vs_MarkovTest.R` |
| 2026-12-09 | `compare_order()`: percentiles en la referencia y diferencia pareada con IC | `R/compare_order.R` |
| 2026-12-09 | Documentación cuantificada de los intervalos de evolución | `R/ckequations.R`, `R/compare2.R`, `desarrollo/simulaciones/sim_evolution.R` |
| 2026-12-09 | `model = "multinomial"` en `P2reg()` y `P2reg_all()` | `R/P2reg.R` |
| 2026-12-09 | Versión 0.1.0.9000; viñetas, NEWS y pkgdown actualizados | `DESCRIPTION`, `vignettes/`, `NEWS.md`, `_pkgdown.yml` |
| 2026-12-09 | `LMAJ2()`: varios *landmarks* (`pool`) y covariables (`formula`, `newdata`) | `R/lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2_pool.R`, `sim_lmaj2_cov.R` |
| 2026-12-09 | `LMAJ2()`: supermodelo *landmark* (`landmark`, `step` en la fórmula); detección de columnas no estimables por QR; `R CMD check --as-cran` | `R/lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2_super.R` |
| 2026-12-10 | Viñetas regeneradas con los datos reales de DIVINE; reproducción de la Tabla 2; textos revisados (test del orden, covariables, supermodelo) | `vignettes/*.Rmd`, `pkgdown/index.md` |
| 2026-12-10 | Informe reproducible del Obj. 2b (STRIVE), probado con los datos sintéticos de demostración; `plot.msm2pred(legend = <posición>)` | `desarrollo/strive/`, `R/compare2.R` |
| 2026-12-10 | Preparación para CRAN: ejemplos y `\value` completos, `Description` con DOI, `Language`, `inst/WORDLIST`, `cran-comments.md`; acentos del `Rd` del paquete corregidos | `DESCRIPTION`, `R/*.R`, `man/`, `inst/WORDLIST`, `cran-comments.md` |

**Cómo reproducir las simulaciones** (desde la raíz del paquete; `R_REPS` controla el número de réplicas):

```bash
Rscript desarrollo/simulaciones/sim_markov_test.R
```

```bash
Rscript desarrollo/simulaciones/sim_lmaj2.R
```

```bash
Rscript desarrollo/simulaciones/sim_ties.R
```

```bash
Rscript desarrollo/simulaciones/sim_evolution.R
```

```bash
Rscript desarrollo/simulaciones/sim_vs_MarkovTest.R
```

```bash
Rscript desarrollo/simulaciones/sim_lmaj2_pool.R
```

```bash
Rscript desarrollo/simulaciones/sim_lmaj2_cov.R
```

```bash
GAMMA=0.15 Rscript desarrollo/simulaciones/sim_lmaj2_super.R
```

```bash
GAMMA=0 Rscript desarrollo/simulaciones/sim_lmaj2_super.R
```

---

## 19. Referencias

- Aalen, O. O. y Johansen, S. (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. *Scandinavian Journal of Statistics*, 5(3), 141–150.
- Agresti, A. (2013). *Categorical Data Analysis* (3.ª ed.). Wiley.
- Albert, A. y Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10.
- Andersen, P. K., Borgan, Ø., Gill, R. D. y Keiding, N. (1993). *Statistical Models Based on Counting Processes*. Springer.
- Anderson, T. W. y Goodman, L. A. (1957). Statistical inference about Markov chains. *Annals of Mathematical Statistics*, 28(1), 89–110.
- Besalú, M. y Gómez Melis, G. (2024). Second order Markov multistate models. *SORT*, 48(2), 209–234. doi:10.57645/20.8080.02.19
- Breslow, N. (1974). Covariance analysis of censored survival data. *Biometrics*, 30(1), 89–99.
- Cochran, W. G. (1954). The combination of estimates from different experiments. *Biometrics*, 10(1), 101–129.
- Datta, S. y Satten, G. A. (2001). Validity of the Aalen–Johansen estimators of stage occupation probabilities and Nelson–Aalen estimators of integrated transition hazards for non-Markov models. *Statistics & Probability Letters*, 55(4), 403–411.
- Davison, A. C. y Hinkley, D. V. (1997). *Bootstrap Methods and their Application*. Cambridge University Press.
- de Wreede, L. C., Fiocco, M. y Putter, H. (2011). mstate: an R package for the analysis of competing risks and multi-state models. *Journal of Statistical Software*, 38(7), 1–30. doi:10.18637/jss.v038.i07
- Efron, B. y Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.
- Hoaglin, D. C. (2016). Misunderstandings about Q and «Cochran's Q test» in meta-analysis. *Statistics in Medicine*, 35(4), 485–495.
- Hoff, R., Putter, H., Mehlum, I. S. y Gran, J. M. (2019). Landmark estimation of transition probabilities in non-Markov multi-state models with covariates. *Lifetime Data Analysis*, 25(4), 660–680.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70.
- Landis, J. R., Heyman, E. R. y Koch, G. G. (1978). Average partial association in three-way contingency tables: a review and discussion of alternative tests. *International Statistical Review*, 46(3), 237–254.
- Mantel, N. (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. *Cancer Chemotherapy Reports*, 50(3), 163–170.
- Mantel, N. y Haenszel, W. (1959). Statistical aspects of the analysis of data from retrospective studies of disease. *Journal of the National Cancer Institute*, 22(4), 719–748.
- McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. En P. Zarembka (ed.), *Frontiers in Econometrics*, 105–142. Academic Press.
- Najera-Zuloaga, J., Besalú, M. y Gómez Melis, G. (2025). Second-order Markov multistate models: nonparametric estimation and inference. Manuscrito enviado.
- Peduzzi, P., Concato, J., Kemper, E., Holford, T. R. y Feinstein, A. R. (1996). A simulation study of the number of events per variable in logistic regression analysis. *Journal of Clinical Epidemiology*, 49(12), 1373–1379.
- Putter, H. y Spitoni, C. (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models: the landmark Aalen–Johansen estimator. *Statistical Methods in Medical Research*, 27(7), 2081–2092. doi:10.1177/0962280216674497
- Prentice, R. L. y Gloeckler, L. A. (1978). Regression analysis of grouped survival data with application to breast cancer data. *Biometrics*, 34(1), 57–67.
- Rodríguez-Girondo, M. y de Uña-Álvarez, J. (2012). A nonparametric test for Markovianity in the illness-death model. *Statistics in Medicine*, 31(30), 4416–4427.
- Schenker, N. y Gentleman, J. F. (2001). On judging the significance of differences by examining the overlap between confidence intervals. *The American Statistician*, 55(3), 182–186.
- Therneau, T. M. y Grambsch, P. M. (2000). *Modeling Survival Data: Extending the Cox Model*. Springer.
- Titman, A. C. y Putter, H. (2022). General tests of the Markov property in multi-state models. *Biostatistics*, 23(2), 380–396. doi:10.1093/biostatistics/kxaa030
- Tutz, G. y Schmid, M. (2016). *Modeling Discrete Time-to-Event Data*. Springer.
- van Houwelingen, H. C. (2007). Dynamic prediction by landmarking in event history analysis. *Scandinavian Journal of Statistics*, 34(1), 70–85.
- van Houwelingen, H. C. y Putter, H. (2012). *Dynamic Prediction in Clinical Survival Analysis*. Chapman & Hall/CRC.
- Venables, W. N. y Ripley, B. D. (2002). *Modern Applied Statistics with S* (4.ª ed.). Springer.
- Vittinghoff, E. y McCulloch, C. E. (2007). Relaxing the rule of ten events per variable in logistic and Cox regression. *American Journal of Epidemiology*, 165(6), 710–718.
- Zeileis, A., Köll, S. y Graham, N. (2020). Various versatile variances: an object-oriented implementation of clustered covariances in R. *Journal of Statistical Software*, 95(1), 1–36.
