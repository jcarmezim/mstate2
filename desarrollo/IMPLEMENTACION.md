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
13. [Pendientes y próximos pasos](#13-pendientes-y-próximos-pasos)
14. [Historial de cambios](#14-historial-de-cambios)
15. [Referencias](#15-referencias)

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
| Validación 2: reproducir Najera-Zuloaga *et al.* con DIVINE | §3.4.2 | `vignette("paper")` (ya existía) | Existente |
| Validación 3: aplicación a STRIVE | §3.4.2 | — | Pendiente (requiere los datos) |
| Covariables y cocientes de riesgo por transición | Obj. 2.2a; §3.2 | Primer orden: `survival::coxph` + *mstate*. Segundo orden: `P2reg()` y `P2reg_all()` (binario cloglog o multinomial) | Existente; corregido en el cambio 4; multinomial en el cambio 10 |
| Envío a CRAN, viñetas reproducibles | Obj. 3 | Fuentes de las viñetas actualizadas | Falta regenerarlas con DIVINE y `R CMD check --as-cran` (§13) |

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
- Un único tiempo *landmark* por llamada. Agregar varios *landmarks* (por ejemplo, «todas las entradas en *j*») cambiaría la escala temporal (*clock-reset*) y queda como extensión.
- Aún no admite covariables. La extensión natural es Hoff *et al.* (2019).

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

## 13. Pendientes y próximos pasos

Ordenados por prioridad para la tesis:

1. **Regenerar las viñetas con DIVINE.** Las fuentes (`vignettes/mstate2.Rmd.orig` y `reference.Rmd.orig`) ya incluyen el test log-rank, `LMAJ2()`, el multinomial y `as_msdata()` con la comparación con *mstate*. Los bloques nuevos se han comprobado con una cohorte simulada con los mismos estados, pero los datos de DIVINE no están en este contenedor. Ejecutar `MSTATE2_DIVINE_DATA=/ruta/MSM_Data.RData Rscript vignettes/precompile.R` y revisar la frase marcada con un comentario en la sección del test (sus conclusiones se escribieron para el LRT).
2. **`R CMD check --as-cran`** con *mstate*, *nnet* y *sandwich* instalados, y envío a CRAN.
3. **`LMAJ2()` con varios *landmarks* y con covariables** (Hoff *et al.*, 2019).
4. **Aplicación a STRIVE** (Obj. 2): 11 transiciones; usar `markov_test()` (log-rank), `LMAJ2()` y, para el primer orden con *mstate*, empates de Breslow (§8.4).
5. Valorar si `compare2()` debe usar intervalos bootstrap por defecto (§11). Ahora no se cambia para no alterar la reproducción del artículo.

---

## 14. Historial de cambios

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

---

## 15. Referencias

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
- Najera-Zuloaga, J., Besalú, M. y Gómez Melis, G. (2025). Second-order Markov multistate models: nonparametric estimation and inference. Manuscrito enviado.
- Peduzzi, P., Concato, J., Kemper, E., Holford, T. R. y Feinstein, A. R. (1996). A simulation study of the number of events per variable in logistic regression analysis. *Journal of Clinical Epidemiology*, 49(12), 1373–1379.
- Putter, H. y Spitoni, C. (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models: the landmark Aalen–Johansen estimator. *Statistical Methods in Medical Research*, 27(7), 2081–2092. doi:10.1177/0962280216674497
- Prentice, R. L. y Gloeckler, L. A. (1978). Regression analysis of grouped survival data with application to breast cancer data. *Biometrics*, 34(1), 57–67.
- Rodríguez-Girondo, M. y de Uña-Álvarez, J. (2012). A nonparametric test for Markovianity in the illness-death model. *Statistics in Medicine*, 31(30), 4416–4427.
- Schenker, N. y Gentleman, J. F. (2001). On judging the significance of differences by examining the overlap between confidence intervals. *The American Statistician*, 55(3), 182–186.
- Therneau, T. M. y Grambsch, P. M. (2000). *Modeling Survival Data: Extending the Cox Model*. Springer.
- Titman, A. C. y Putter, H. (2022). General tests of the Markov property in multi-state models. *Biostatistics*, 23(2), 380–396. doi:10.1093/biostatistics/kxaa030
- Tutz, G. y Schmid, M. (2016). *Modeling Discrete Time-to-Event Data*. Springer.
- Venables, W. N. y Ripley, B. D. (2002). *Modern Applied Statistics with S* (4.ª ed.). Springer.
- Vittinghoff, E. y McCulloch, C. E. (2007). Relaxing the rule of ten events per variable in logistic and Cox regression. *American Journal of Epidemiology*, 165(6), 710–718.
- Zeileis, A., Köll, S. y Graham, N. (2020). Various versatile variances: an object-oriented implementation of clustered covariances in R. *Journal of Statistical Software*, 95(1), 1–36.
