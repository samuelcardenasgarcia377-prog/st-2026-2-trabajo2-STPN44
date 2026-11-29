https://github.com/samuelcardenasgarcia377-prog/st-2026-2-trabajo2-STPN44 — Equipo STPN44

# Trabajo 2 · Equipo STPN44 — Escala, orden de integración, identificación, estimación y validación de modelos ARIMA

Series de tiempo univariadas (3009297), UNAL Medellín, 2026-II. Prof. Juan Pablo Valencia Arango.

## Integrantes y lo que hizo cada uno

| Integrante | Qué hizo |
|---|---|
| Andrés Felipe Cadavid Sanguino | Revisión final del repositorio y del informe contra el enunciado; corrección de las verificaciones del bono que fallaban (`verificar_adf()` en `R/02` y `eacf_propia()` en `R/03`); actualización de la lectura de la EACF en 5a y 5b; fechas del informe y de las diapositivas; README; ejecución y render de cierre, `exposicion/STPN44.pdf` y etiqueta `v1.0` |
| Samuel Cárdenas García | Estructura del repositorio y `.gitignore`; todo el código de `R/00` a `R/05` (lectura y fichas, Box–Cox y perfil de λ, Dickey y Fuller propia, ACF, PACF y EACF, `ajustar_modelo()` y CSS, validación); `analisis/correr-todo.R`; el informe (`informe.qmd`), las figuras y la fuente de las diapositivas (`STPN44.qmd`); primera versión del README y de la tabla de herramientas (con el apoyo descrito en la declaración de IA) |

## Qué contiene el repositorio

| Archivo | Contenido | Autor |
|---|---|---|
| `datos/STPN44-serie-{1,2,3}.csv` | Las tres series, tal como se entregaron (no se modificó ninguna observación) | Profesor |
| `R/00-lectura.R` | `leer_serie()`, ficha de la serie, formato numérico y gráfico de la serie | Samuel Cárdenas García |
| `R/01-transformacion.R` | `boxcox_tr()`, `boxcox_inv()`, `perfil_lambda()` (con jacobiano), relación dispersión–nivel por bloques, gráficos | Samuel Cárdenas García |
| `R/02-integracion.R` | Diferencias, tabla de varianzas y r1, Dickey y Fuller aumentada propia, valores críticos, prueba de θ0 | Samuel Cárdenas García; corrección de `verificar_adf()`: Andrés Felipe Cadavid Sanguino |
| `R/03-identificacion.R` | ACF y PACF con sus bandas, EACF propia | Samuel Cárdenas García; reescritura de `eacf_propia()`: Andrés Felipe Cadavid Sanguino |
| `R/04-modelos.R` | `ajustar_modelo()`, `criterios()`, CSS propio con `optim()` | Samuel Cárdenas García |
| `R/05-validacion.R` | Raíces, Ljung–Box propia, Jarque–Bera, prueba t, sobreajuste y el formato de seis elementos | Samuel Cárdenas García |
| `analisis/correr-todo.R` | Carga `R/`, corre las tres series en orden, guarda figuras, resultados y `sesion-info.txt`, y rellena las tablas marcadas de este README | Samuel Cárdenas García |
| `informe/informe.qmd`, `informe/informe.html` | Informe (fuente y renderizado) | Samuel Cárdenas García; lectura de la EACF (5a, 5b), fecha y render final: Andrés Felipe Cadavid Sanguino |
| `exposicion/STPN44.qmd`, `exposicion/STPN44.pdf` | Siete diapositivas de la exposición (fuente y PDF) | Samuel Cárdenas García (fuente); fecha de la portada y PDF: Andrés Felipe Cadavid Sanguino |
| `figs/` | Figuras que produce `correr-todo.R` | (generado) |
| `sesion-info.txt` | Salida de `sessionInfo()` de la máquina en la que se cerró la entrega | (generado) |

**Archivos reutilizados del Trabajo 1 o de tareas.** Ninguno: todo el código y el texto de este repositorio se escribieron para el Trabajo 2.

## Cómo se corre

Requiere R 4.3 o posterior y, para el informe y las diapositivas, Quarto con una instalación de LaTeX (por ejemplo TinyTeX).

```r
install.packages(c("urca", "TSA", "forecast", "knitr", "rmarkdown"))
```

Desde la raíz del repositorio:

```bash
Rscript -e 'source("analisis/correr-todo.R")'   # figuras en figs/, resultados, sesion-info.txt y tablas de este README
quarto render informe/informe.qmd               # informe/informe.html
quarto render exposicion/STPN44.qmd             # exposicion/STPN44.pdf
```

Paquetes y versiones (los escribe `correr-todo.R`; el detalle completo está en `sesion-info.txt`):

<!-- VERSIONES:INICIO -->
- R 4.6.1; urca 1.3.4; TSA 1.3.1; forecast 9.0.2; knitr 1.52; rmarkdown 2.32.

<!-- VERSIONES:FIN -->

Tiempo de ejecución:

<!-- TIEMPO:INICIO -->
- Tiempo de ejecucion observado de `analisis/correr-todo.R`: 7 segundos.

<!-- TIEMPO:FIN -->

## Resumen de resultados

σ̂² es la de la máxima verosimilitud exacta del modelo elegido; AIC y SBC son los de la regla del curso (muestra común de N residuos, ver sección 6c del informe); el valor p es el de Ljung–Box con m − p − q grados de libertad. La tabla la escribe `correr-todo.R` desde los resultados, no se edita a mano.

<!-- RESUMEN:INICIO -->
| Serie | lambda | d | Constante | Modelo elegido | sigma^2 (ML exacta) | AIC (curso) | SBC (curso) | Valor p Ljung-Box |
|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 1 | no (theta0 = 0) | ARIMA(0,1,2) | 9,28122 | 362,20 | 368,37 | 0,1347 |
| 2 | 0 | 1 | no (theta0 = 0) | ARIMA(1,1,0) | 0,00235 | -1243,83 | -1240,50 | 0,2378 |
| 3 | 1 | 0 | recta (b0, b1) | ARIMA(1,0,0) + recta | 0,00446 | -767,72 | -758,85 | 0,7452 |

<!-- RESUMEN:FIN -->

## Tabla de herramientas

Una fila por cada función de paquete que interviene en una decisión del análisis. Las funciones de lectura (`read.csv`) y de gráficos (`png`, `plot`, `qqnorm`, `qqline`, `abline`, `legend`) no deciden nada y no se listan. Todas las funciones de paquete que se usan son de los paquetes base de R (`stats`) o de `urca`, `TSA` y `forecast`.

| Función | Qué calcula | Argumentos que fijó el equipo | Valores por defecto que afectan el resultado | Alternativa descartada | Cómo se verificó la salida |
|---|---|---|---|---|---|
| `stats::arima()` | Verosimilitud gaussiana exacta (filtro de Kalman) de un ARIMA(p,d,q) con regresores; coeficientes, matriz de covarianzas, σ̂² y residuos. Se usa en el perfil de λ, en `ajustar_modelo()` y en el sobreajuste | `order = c(p,d,q)`; `method = "ML"` (y `"CSS"` solo en 6b); `include.mean = constante` cuando d = 0; `xreg = cbind(t = 1:n)` para la recta y, con d = 1, para θ0 (`arima()` diferencia el regresor y `t` produce la deriva) | `method` por defecto es `"CSS-ML"`; `include.mean = TRUE` pero se ignora si d > 0 (por eso θ0 entra por `xreg`); `transform.pars = TRUE`; `optim.method = "BFGS"`; `SSinit = "Gardner1980"`; `kappa = 1e6` (a priori difusa con d > 0); en CSS `n.cond = d + p`; la matriz de covarianzas sale de un hessiano numérico | `method = "CSS-ML"` (por defecto): arranca en CSS y no garantiza que el resultado final sea la ML exacta que pide 6a; `arima0()` | `criterios()` compara AIC/BIC de R con el AIC/SBC del curso sobre los mismos residuos; las raíces de cada modelo se revisan fuera del círculo unitario (7a); `css_propio()` reproduce `arima(method = "CSS")` (Apéndice A) |
| `stats::acf()`, `stats::pacf()` | ACF muestral (divisor n) y PACF muestral | `lag.max = m` con m justificado en el informe; `plot = FALSE` (los gráficos y las bandas son propios) | `type = "correlation"`; `demean = TRUE`; las bandas que dibuja por defecto son solo ±1,96/√n, que no sirven para la pregunta "¿se corta tras q?" | `forecast::Acf()` y la banda por defecto; se calculan las bandas de Bartlett | La tabla de varianzas reporta r1 y coincide con la primera barra de la ACF dibujada |
| `stats::optim()` | Mínimos de la suma de cuadrados condicional (`css_propio()`) | `method = "BFGS"`; `control = list(reltol = 1e-14, maxit = 2000, parscale = ...)` | `reltol` por defecto ≈ 1,5e-8 y `maxit = 100`; gradiente por diferencias finitas | `method = "Nelder-Mead"`: más lento y menos preciso cerca del óptimo | Los coeficientes coinciden con `arima(method = "CSS")` a menos de 5e-3 (Apéndice A) |
| `stats::optimize()`, `stats::uniroot()` | Refinan λ̂ dentro de la rejilla y los extremos del intervalo del 95 % del perfil | Intervalos de búsqueda alrededor del máximo de la rejilla; `maximum = TRUE` | `tol` por defecto (≈ 1,2e-4) en ambas | Reportar solo el máximo de la rejilla (precisión 0,05) | El perfil propio coincide con `arima()` + jacobiano en tres valores de λ (Apéndice A) |
| `stats::lm()`, `stats::lm.fit()` | OLS: pendiente log–log de la dispersión contra el nivel; recta de la serie 3 (identificación); regresiones iteradas de la EACF | `lm(log(sdd) ~ log(media))`; `lm(g ~ tt)`; `lm.fit(X, y)` | `lm()` incluye intercepto; `lm.fit()` no lo incluye (la EACF trabaja con la serie centrada) | Para la recta, la estimación conjunta con el ARMA (se hace en la sección 6 por ML) | La EACF propia se contrasta con `TSA::eacf()` (Apéndice A) |
| `stats::qt()`, `pt()`, `qchisq()`, `pchisq()` | Valores críticos y valores p de las pruebas t, Ljung–Box y Jarque–Bera | `qt(0.975, gl)`, `qchisq(0.95, gl)`; `lower.tail = FALSE` para los valores p de χ² | `lower.tail = TRUE` | La normal en lugar de la t (descartada: n finito) y la normal o la t para Dickey y Fuller (no corresponden) | Los grados de libertad (n − parámetros; m − p − q) se imprimen junto a cada prueba |
| `stats::approx()` | Interpola linealmente en 1/n la tabla de valores críticos de Dickey y Fuller (Fuller, 1976, tabla 8.5.2) | `x = 1/tamaños de la tabla`, `xout = 1/n` | `rule = 1` (NA fuera del rango; 1/n queda dentro) | Los valores críticos asintóticos (n = ∞) | Se imprimen los tres críticos junto al estadístico; τ coincide con `urca::ur.df()` |
| `stats::polyroot()` | Raíces de φ̂(B) y θ̂(B) | Coeficientes en orden creciente: `c(1, -phi)` y `c(1, -theta_arima)` | Ninguno | Raíces del polinomio característico en z (invierten el criterio) | Para el AR(1) la raíz es 1/φ̂ (7a) |
| `stats::AIC()`, `stats::BIC()` | AIC y BIC de R sobre la ML exacta | Solo como referencia, sobre candidatos estimados por ML exacta | Usan todos los residuos del modelo, no la muestra común de N residuos | Usarlos como regla de selección (la rúbrica exige la regla del curso sobre N residuos comunes) | Se muestran junto al AIC y SBC del curso en 6c |
| `stats::Box.test()` | Verificación de la prueba de Ljung–Box propia | `type = "Ljung-Box"`, `lag = m`, `fitdf = p + q` | `type = "Box-Pierce"` y `fitdf = 0` por defecto: ambos cambian el resultado | Box–Pierce; `fitdf = 0` (grados de libertad m) | Q y valor p coinciden con `ljung_box_propia()` (Apéndice A) |
| `urca::ur.df()` | Verificación de la Dickey y Fuller aumentada propia | `type = "none" / "drift" / "trend"`; `lags = k`; `selectlags = "Fixed"` | `lags = 1` por defecto | Usarla como implementación principal (el bono pide la propia) | τ coincide con `adf_propia()` a 1e-8 (Apéndice A) |
| `TSA::eacf()` | Verificación de la tabla EACF propia | `ar.max = 7`, `ma.max = 13` | El umbral de los símbolos es 2/√(n − k − j − 1) | Leer la EACF solo del paquete | Diferencia máxima entre tablas y fracción de símbolos iguales (Apéndice A) |
| `forecast::auto.arima()` | Selección automática de orden, solo como contraste después de la identificación propia | `seasonal = FALSE`, `stepwise = FALSE`, `approximation = FALSE`, `ic = "aicc"`; en la serie 3 también con `xreg = t` | `test = "kpss"` decide d; `stepwise = TRUE` y `approximation = TRUE` en series largas; `max.p = max.q = 5`; `allowdrift = allowmean = TRUE` | Tomar su orden como el modelo elegido (la rúbrica lo califica en cero) | Se compara con el modelo elegido y se explica la diferencia por la prueba KPSS y el AICc (6d) |
| `forecast::arimaorder()` | Extrae (p, d, q) del objeto de `auto.arima()` | Ninguno | Ninguno | Leer el orden del texto impreso | Se imprime junto al modelo elegido en 6d |

## Implementación propia (bono)

Cada pieza está escrita en R base y se verifica contra la función de paquete en el Apéndice A del informe; los bloques de verificación corren dentro de `analisis/correr-todo.R`.

| Pieza | Archivo y función | Verificación |
|---|---|---|
| Dickey y Fuller aumentada con selección de rezagos | `R/02-integracion.R`: `adf_propia()` | `verificar_adf()` frente a `urca::ur.df()` |
| Perfil de log-verosimilitud de λ con jacobiano | `R/01-transformacion.R`: `perfil_lambda()` | `verificar_perfil()` frente a `arima()` + jacobiano en tres valores de λ |
| Mínimos cuadrados condicionales con `optim()` | `R/04-modelos.R`: `css_propio()` | `verificar_css()` frente a `arima(method = "CSS")` |
| Tabla EACF por regresiones iteradas | `R/03-identificacion.R`: `eacf_propia()` | `verificar_eacf()` frente a `TSA::eacf()` |
| Ljung–Box con m − p − q grados de libertad | `R/05-validacion.R`: `ljung_box_propia()` | `verificar_ljung_box()` frente a `Box.test()` |

## Declaración de uso de IA

Se usó un asistente de IA (Claude, de Anthropic) en la etapa final del trabajo. Las tres viñetas siguientes corresponden a la etapa de Samuel Cárdenas García (análisis, informe y diapositivas); la revisión final de Andrés Felipe Cadavid Sanguino se declara en la subsección del final.

- **Lo que se pidió:** revisar el repositorio y el informe contra el enunciado, completar lo que faltaba (README, `.gitignore`, diapositivas y guía de entrega) y comprobar que las afirmaciones del texto del informe coincidieran con los datos.
- **Lo que se recibió:** el borrador de este README y de la tabla de herramientas, el archivo de las diapositivas, cambios al código y al informe (el relleno automático de las tablas de este README, la sensibilidad del perfil de λ de la serie 2 al número de términos del jacobiano, una tabla con el Ljung–Box de los órdenes descartados y la corrección del texto sobre r1 de la segunda diferencia de la serie 1) y una réplica independiente en Python de fichas, varianzas, pruebas de Dickey y Fuller, estimaciones por máxima verosimilitud exacta, criterios de información y sobreajuste, usada solo para contrastar el texto.
- **Lo que se verificó por cuenta propia:** se corrió `analisis/correr-todo.R` completo (R 4.4.1, unos 44 segundos) y se renderizó `informe/informe.html` antes de la primera versión de la entrega; los bloques de verificación del bono quedaron en el Apéndice A del informe, donde la revisión final encontró y corrigió las dos piezas que no coincidían (ver la subsección siguiente).

### Revisión final (Andrés Felipe Cadavid Sanguino)

- **Lo que se pidió:** revisar el repositorio completo contra el enunciado y la rúbrica, correr `correr-todo.R` en limpio, comprobar que cada bloque de verificación del bono coincidiera y cerrar la entrega (README, render, PDF de las diapositivas y etiqueta).
- **Lo que se recibió:** el diagnóstico de dos verificaciones del bono que fallaban y su corrección: `verificar_adf()` marcaba "no coincide" porque `all.equal()` comparaba también el atributo `names` de τ, y `eacf_propia()` no seguía las regresiones iteradas de Tsay y Tiao (el rezago h debe usar el residuo de la iteración i − h, la entrada (k, j) usa los coeficientes de la iteración j + 1 y el umbral es 2/√(n − k − j − 1)); la nueva lectura de la EACF en 5a y 5b; la corrección de las fechas que salían "Invalid Date"; el llenado de este README; y un contraste independiente con `urca::ur.df()` y `forecast::auto.arima()` que llega a las mismas decisiones de diferencias.
- **Lo que se verificó por cuenta propia:** se corrió `correr-todo.R` y se renderizaron el informe y las diapositivas en la máquina de cierre (R 4.6.1, ver `sesion-info.txt`); las seis filas de `verificar_adf()` dan `TRUE`; la EACF propia difiere de `TSA::eacf()` en menos de 1e-12 con 100 % de símbolos iguales en las tres series; las verificaciones del perfil, de CSS y de Ljung–Box siguen coincidiendo; se revisó a mano que las lecturas de la EACF del informe coincidan con las tablas calculadas y que el modelo elegido, los coeficientes, los criterios y las pruebas de validación no cambiaran con las correcciones.
