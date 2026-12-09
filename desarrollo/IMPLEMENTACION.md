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
2. [Notación y dos definiciones de «historia»](#2-notación-y-dos-definiciones-de-historia)
3. [Cambio 1: test log-rank del orden de Markov, estratificado por tiempo](#3-cambio-1-test-log-rank-del-orden-de-markov-estratificado-por-tiempo)
4. [Cambio 2: estimador landmark Aalen–Johansen por historia (`LMAJ2`)](#4-cambio-2-estimador-landmark-aalenjohansen-por-historia-lmaj2)
5. [Cambio 3: `prep2()` guarda todos los movimientos y el estado de entrada](#5-cambio-3-prep2-guarda-todos-los-movimientos-y-el-estado-de-entrada)
6. [Cambio 4: `P2reg_all()` aplica `min.events` por destino](#6-cambio-4-p2reg_all-aplica-minevents-por-destino)
7. [Cambio 5: test Wald relegado y contrastes no duplicados](#7-cambio-5-test-wald-relegado-y-contrastes-no-duplicados)
8. [Pendientes y próximos pasos](#8-pendientes-y-próximos-pasos)
9. [Historial de cambios](#9-historial-de-cambios)
10. [Referencias](#10-referencias)

---

## 1. Correspondencia entre el plan y el paquete

| Compromiso del plan | Sección del plan | Implementación en `mstate2` | Estado |
|---|---|---|---|
| Contrastar la propiedad de Markov **transición a transición** y cuantificar la evidencia en su contra | Obj. 2.1; §3.3.1 | `markov_test()`: test log-rank estratificado por tiempo (por defecto), razón de verosimilitudes (LRT) y Wald; p-valores ajustados por Holm | **Implementado** (cambios 1 y 5) |
| Agrupar a los pacientes en *j* según el **estado previo desde el que entraron** en *j* (enfoque de Titman y Putter) | §3.3.1 | `markov_test(history = "entry")`, `LMAJ2(history = "entry")` | **Implementado** (cambios 1, 3 y 4) |
| Calcular el **landmark Aalen–Johansen** de $P_{hjk}(t,u)$ por separado para cada estado previo *h* | §3.3.1 | `LMAJ2()` | **Implementado** (cambio 2) |
| Ajustar modelos de segundo orden donde se rechace Markov | §3.3.2 | `P2est()`, `P2boot()`, `ckequations()` (ya existían) | Existente |
| Comparar segundo y primer orden con **diferencias absolutas e IC del 95%** | §3.3.2 | `LMAJ2()$diff` (no paramétrico, bootstrap pareado); `compare_order()` y `divergence()` (modelo homogéneo) | **Implementado** (cambio 2); en `compare_order()` queda una mejora pendiente (§8) |
| Funciones de preparación de datos, estimación y visualización **con las convenciones de *mstate*** | Obj. 3; §3.4.1 | `msprep2()`, `probtrans2()`, `as_tmat()`, `plot.*` | Existente |
| Validación 1: el estimador de segundo orden reproduce el de primer orden cuando se cumple Markov | §3.4.2 | Tests de `markov_test()` (no rechaza bajo primer orden) y de `LMAJ2()` (coincide con las proporciones empíricas y con Chapman–Kolmogorov) | **Implementado** |
| Validación 2: reproducir Najera-Zuloaga *et al.* con DIVINE | §3.4.2 | `vignette("paper")` (ya existía) | Existente |
| Validación 3: aplicación a STRIVE | §3.4.2 | — | Pendiente (requiere los datos) |
| Covariables y cocientes de riesgo por transición | Obj. 2.2a; §3.2 | Primer orden: `survival::coxph` + *mstate*. Segundo orden: `P2reg()` y `P2reg_all()` | Existente; corregido en el cambio 4 |
| Envío a CRAN, viñetas reproducibles | Obj. 3 | — | Pendiente (§8) |

---

## 2. Notación y dos definiciones de «historia»

El paquete trabaja en **tiempo discreto**, con un panel con una fila por paciente y día (el formato de DIVINE). Se usa esta notación:

- $X_s$ es el estado en el tiempo $s$.
- $j$ es el estado actual ($X_{s-1}=j$).
- $\ell$ (o $k$) es el destino ($X_s=\ell$).
- $\tilde N_{hj\ell}(s)$ y $\tilde Y_{hj}(s-1)$ son los procesos de conteo de `prep2()`.

El modelo de segundo orden del artículo metodológico condiciona en el **estado del día anterior**:

$$P_{hj\ell} = P(X_s=\ell \mid X_{s-1}=j,\ X_{s-2}=h).$$

En cambio, el plan (§1.3 y §3.3.1) define la historia como **el estado desde el que se entró en *j***, es decir, el estado distinto anterior a la estancia actual («individuals currently in state *j* are partitioned according to the previous state *h* from which they entered *j*»). Las dos definiciones **no son equivalentes**:

| | `history = "lag"` ($h = X_{s-2}$) | `history = "entry"` (estado de entrada) |
|---|---|---|
| Paciente que pasó de NIV a MV hace 5 días | $h$ = MV (ya llevaba un día en MV) | $h$ = NIV |
| Qué distingue | «recién llegado hoy desde *h*» frente a «ya estaba en *j*»: mezcla el **origen** con la **duración** | el **camino** por el que se llegó a *j*, sea cual sea la duración |
| Modelo asociado | segundo orden del artículo (`P2est`) | grupos de historia de Titman y Putter (2022), que es lo que propone el plan |

En un modelo progresivo como el de STRIVE (Admisión → NIV/HFNC → MV/ECMO → …), la pregunta clínica del plan («¿importa si llegó a MV desde NIV o directamente desde la admisión?») corresponde a `history = "entry"`. La definición `"lag"` se mantiene porque es la del modelo de segundo orden del artículo, pero **conviene declarar explícitamente cuál se usa en cada análisis de la tesis**.

---

## 3. Cambio 1: test log-rank del orden de Markov, estratificado por tiempo

**Funciones:** `markov_test(object, method = "logrank", by = c("transition", "state"), history = c("lag", "entry"))`.
**Archivos:** `R/markov_test.R`, `tests/testthat/test-markov-test.R`, `desarrollo/simulaciones/sim_markov_test.R`.

### 3.1 Motivación

Hasta ahora, la rama `extensiones` ofrecía dos tests del orden de Markov:

- el **LRT de Anderson y Goodman (1957)**, que agrega los conteos sobre todo el seguimiento;
- un **Wald (Q de Cochran)**.

Ambos suponen que la cadena es **homogénea en el tiempo**: comparan $\sum_s \tilde N_{hj\ell}(s) / \sum_s \tilde Y_{hj}(s-1)$ entre historias. En datos hospitalarios esto es poco realista, porque el riesgo diario de pasar a ventilación o de morir cambia con los días desde el ingreso. Además, la **composición de historias** también cambia con el tiempo: los «recién llegados» se concentran en los primeros días.

Cuando la probabilidad de transición depende de $s$ y la mezcla de historias también, comparar historias con datos agregados confunde el efecto del tiempo con el de la historia. Es una paradoja de Simpson, y produce **rechazos falsos de la propiedad de Markov**: en la simulación del §3.6, el LRT rechaza el 8% de las transiciones a un nivel nominal del 5%, con una cadena que sí es de primer orden.

El plan (§3.3.1) propone el enfoque de **Titman y Putter (2022)**: comparar, entre los pacientes que están en el mismo estado **en el mismo momento**, las transiciones observadas en cada grupo de historia con las esperadas bajo Markov, mediante estadísticos de tipo log-rank. El test log-rank estratificado por tiempo es la traducción directa de esa idea al tiempo discreto.

### 3.2 Método

Se fija un estado actual $j$ y una definición de historia $g$ (`"lag"` o `"entry"`). En cada tiempo $s$ se forma la tabla de contingencia historia × destino de los pacientes en riesgo en $j$ en $s-1$:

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

- **Por defecto, y para la tesis**, usar `markov_test(d)` (log-rank) con `history = "entry"` cuando la pregunta sea la del plan, es decir, el camino por el que se llegó al estado.
- Usar `method = "lrt"` como análisis de sensibilidad, o cuando haya razones para suponer homogeneidad temporal, o cuando las historias no se solapen en el tiempo.
- Informar siempre de los p-valores ajustados por Holm (`p.adj`), porque se contrastan muchas transiciones a la vez (Holm, 1979).

---

## 4. Cambio 2: estimador landmark Aalen–Johansen por historia (`LMAJ2`)

**Funciones:** `LMAJ2(object, j, t, nsteps, history, baseline = c("LMAJ", "Markov AJ"), B)`, `plot.LMAJ2()`.
**Archivos:** `R/lmaj2.R`, `tests/testthat/test-lmaj2.R`, `desarrollo/simulaciones/sim_lmaj2.R`.

### 4.1 Motivación

El plan (§3.3.1) propone calcular «*the landmark Aalen-Johansen estimator (Putter y Spitoni, 2018) of the conditional transition probability $P_{hjk}(t,u)$ … separately for each preceding state $h$*». En §3.3.2 añade la comparación con la estimación de primer orden, «*reporting absolute differences and 95% confidence intervals*».

Las predicciones a $n$ pasos del paquete (`ckequations()`) dependen de un **modelo**: cadena de segundo orden **homogénea**. Hacía falta un estimador **no paramétrico** que:

- no suponga homogeneidad;
- no suponga que la historia relevante es solo el estado previo;
- sirva a la vez de estimación propia y de **comprobación del modelo**.

### 4.2 Método

Se fija el tiempo *landmark* $t$ y el estado $j$. Sea $\mathcal L_h$ el conjunto de pacientes con $X_t=j$ e historia $h$ (`"lag"`: $X_{t-1}=h$; `"entry"`: entraron en $j$ desde $h$). Para cada grupo se calcula el **estimador de Aalen–Johansen en tiempo discreto**:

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
- **Relación con el modelo de segundo orden.** Si el modelo homogéneo de segundo orden es correcto, las curvas de `LMAJ2(history = "lag")` deben coincidir con las de `ckequations()`. Compararlas es un diagnóstico del modelo.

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

## 5. Cambio 3: `prep2()` guarda todos los movimientos y el estado de entrada

**Archivo:** `R/prep2.R`. Nuevo componente `moves`, con una fila por paciente y movimiento de un paso y las columnas `id, h, j, l, s, d, entered_from` más las covariables. `h` vale `NA` en el primer movimiento.

- `entered_from` es el estado desde el que se entró en la estancia actual en $j$ (el estado distinto anterior). Vale `NA` si el seguimiento empezó en esa estancia. Se calcula numerando las rachas de estados iguales: es el estado de la fila anterior al inicio de la racha.
- `triples` es ahora `moves` sin los primeros movimientos. Los conteos $\tilde N$ e $\tilde Y$ no cambian.
- `P2est()` guarda los conteos por tiempo (`N`), que necesita el test log-rank.

**Por qué:** es la información mínima para definir la historia de entrada (§2) y para que `LMAJ2()` aplique Aalen–Johansen con censura.

**Validación:** test *«moves keep every one-step move, with the entry state of the sojourn»*, con un panel construido a mano.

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

## 8. Pendientes y próximos pasos

Ordenados por prioridad para la tesis:

1. **Viñetas.** Añadir el test log-rank, `history = "entry"` y `LMAJ2()` a `vignettes/mstate2.Rmd.orig` y a `reference.Rmd.orig`, y regenerarlas (están precompiladas). Este contenedor no tiene *knitr* ni *mstate*.
2. **Comparar con `mstate::MarkovTest()`** (la implementación de Titman y Putter en tiempo continuo) sobre los mismos datos, cuando *mstate* esté disponible. Es una validación externa del cambio 1.
3. **`compare_order()`**: la referencia de primer orden usa intervalos de Wald, y las curvas de segundo orden usan intervalos percentiles o de evolución. Conviene unificar en el bootstrap pareado y añadir la diferencia con su IC, como en `LMAJ2()$diff`.
4. **Intervalos de evolución** (`ckequations(P2est)`): en la revisión cubrían ≈100% y eran ~3,5 veces más anchos que los bootstrap (0,46 frente a 0,13). `overlap_step()` con ellos subestima cuánto tiempo importa la historia. Hay que recomendar `P2boot()` en la documentación y valorar cambiar el valor por defecto de `compare2()`.
5. **`P2reg()` multinomial.** Los modelos binarios por destino no garantizan que las probabilidades sumen ≤ 1. Un logit multinomial (o cloglog por razón de continuación) lo resolvería (Tutz y Schmid, 2016).
6. **`LMAJ2()` con varios *landmarks* y con covariables** (Hoff *et al.*, 2019).
7. Subir la versión a `0.1.0.9000` y preparar el envío a CRAN (`R CMD check --as-cran` con *mstate* instalado).
8. **Aplicación a STRIVE** (Obj. 2): 11 transiciones, `history = "entry"`.

---

## 9. Historial de cambios

| Fecha | Cambio | Archivos principales |
|---|---|---|
| 2026-12-09 | Test log-rank estratificado por tiempo (por defecto), `history = "entry"`, sin contrastes duplicados | `R/markov_test.R` |
| 2026-12-09 | `LMAJ2()` y `plot.LMAJ2()` | `R/lmaj2.R` |
| 2026-12-09 | `prep2()$moves`, `entered_from`; `P2est()$N` | `R/prep2.R`, `R/P2est.R` |
| 2026-12-09 | `P2reg_all()`: `min.events` por destino | `R/P2reg.R` |
| 2026-12-09 | Tests (430 superados) y simulaciones de validación | `tests/testthat/`, `desarrollo/simulaciones/` |

**Cómo reproducir las simulaciones** (desde la raíz del paquete; `R_REPS` controla el número de réplicas):

```bash
Rscript desarrollo/simulaciones/sim_markov_test.R
```

```bash
Rscript desarrollo/simulaciones/sim_lmaj2.R
```

---

## 10. Referencias

- Aalen, O. O. y Johansen, S. (1978). An empirical transition matrix for non-homogeneous Markov chains based on censored observations. *Scandinavian Journal of Statistics*, 5(3), 141–150.
- Albert, A. y Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika*, 71(1), 1–10.
- Andersen, P. K., Borgan, Ø., Gill, R. D. y Keiding, N. (1993). *Statistical Models Based on Counting Processes*. Springer.
- Anderson, T. W. y Goodman, L. A. (1957). Statistical inference about Markov chains. *Annals of Mathematical Statistics*, 28(1), 89–110.
- Besalú, M. y Gómez Melis, G. (2024). Second order Markov multistate models. *SORT*, 48(2), 209–234. doi:10.57645/20.8080.02.19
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
- Rodríguez-Girondo, M. y de Uña-Álvarez, J. (2012). A nonparametric test for Markovianity in the illness-death model. *Statistics in Medicine*, 31(30), 4416–4427.
- Titman, A. C. y Putter, H. (2022). General tests of the Markov property in multi-state models. *Biostatistics*, 23(2), 380–396. doi:10.1093/biostatistics/kxaa030
- Tutz, G. y Schmid, M. (2016). *Modeling Discrete Time-to-Event Data*. Springer.
- Vittinghoff, E. y McCulloch, C. E. (2007). Relaxing the rule of ten events per variable in logistic and Cox regression. *American Journal of Epidemiology*, 165(6), 710–718.
