# correr-todo.R -- corre las tres series, de principio a fin, desde la raiz del repo:
#   source("analisis/correr-todo.R")
# Guarda figuras en figs/, resultados en analisis/resultados.rds y sessionInfo() en
# sesion-info.txt. Rutas relativas; sin intervencion.

if (!file.exists("R/00-lectura.R")) stop("Ejecute desde la raiz del repositorio (st-2026-2-trabajo2-STPN44).")
for (p in c("urca", "TSA", "forecast")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Falta el paquete ", p, ": install.packages('", p, "')")
}
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
dir.create("figs", showWarnings = FALSE)
t_ini <- Sys.time()

# ---- Configuracion: decisiones del equipo (cada una se sustenta con evidencia en el informe) ----
# lambda: valor de Box y Cox elegido; spec_nivel: especificacion determinista de la prueba
# de Dickey y Fuller sobre g(Z); tendencia: TRUE si la evidencia dice "estacionaria alrededor
# de una recta"; d: numero de diferencias; constante: theta0 (solo si d = 1);
# candidatos: pares (p, q); elegido: nombre del modelo elegido (ver seccion 6 del informe).
config <- list(
  s1 = list(id = 1, archivo = "datos/STPN44-serie-1.csv",
            nombre = "Diferencial de tarifa por contenedor frente al puerto de Bah\u00eda Sur",
            unidad = "d\u00f3lares por contenedor", frecuencia = "semanal",
            lambda = 1, spec_nivel = "c", spec_alt = "ct", tendencia = FALSE, d = 1, constante = FALSE,
            b_bloque = 11, m_acf = 20, m_lb = 20, orden_perfil = NULL,
            candidatos = list(c(0, 2), c(3, 0), c(1, 1)), elegido = "ARIMA(0,1,2)",
            descartados = list(c(1, 0), c(0, 1))),
  s2 = list(id = 2, archivo = "datos/STPN44-serie-2.csv",
            nombre = "Contenedores de transbordo movilizados en la semana",
            unidad = "TEU", frecuencia = "semanal",
            lambda = 0, spec_nivel = "ct", spec_alt = "c", tendencia = FALSE, d = 1, constante = FALSE,
            b_bloque = 13, m_acf = 20, m_lb = 20, orden_perfil = c(0, 1, 1),
            candidatos = list(c(1, 0), c(0, 1), c(1, 1)), elegido = "ARIMA(1,1,0)"),
  s3 = list(id = 3, archivo = "datos/STPN44-serie-3.csv",
            nombre = "Profundidad m\u00ednima del canal de acceso seg\u00fan la batimetr\u00eda mensual",
            unidad = "metros", frecuencia = "mensual",
            lambda = 1, spec_nivel = "ct", spec_alt = "c", tendencia = TRUE, d = 0, constante = TRUE,
            b_bloque = 12, m_acf = 24, m_lb = 24, orden_perfil = c(1, 0, 0),
            candidatos = list(c(1, 0), c(2, 0), c(1, 1)), elegido = "ARIMA(1,0,0) + recta",
            descartados = list(c(0, 1)))
)

analizar_serie <- function(cfg) {
  tag <- paste0("s", cfg$id)
  dat <- leer_serie(cfg$archivo); z <- dat$valor; n <- length(z)
  out <- list(cfg = cfg, dat = dat, ficha = ficha_serie(dat, cfg$nombre, cfg$unidad, cfg$frecuencia))
  cat("== Serie", cfg$id, ":", cfg$nombre, "\n")

  # --- Seccion 3: escala ---
  graficar_serie(dat, paste0("Serie ", cfg$id, ": ", cfg$nombre), cfg$unidad,
                 file.path("figs", paste0(tag, "-serie.png")))
  bl <- bloques_sd_nivel(z, cfg$b_bloque)
  out$bloques <- bl
  if (bl$aplica) graficar_bloques(bl, paste0("Serie ", cfg$id, ": dispersi\u00f3n vs nivel"),
                                  file.path("figs", paste0(tag, "-sd-nivel.png")))
  out$positiva <- all(z > 0)
  if (out$positiva && !is.null(cfg$orden_perfil)) {
    pf <- perfil_lambda(z, cfg$orden_perfil, tendencia = cfg$tendencia)
    out$perfil <- pf
    graficar_perfil(pf, cfg$lambda, paste0("Serie ", cfg$id, ": perfil de lambda"),
                    file.path("figs", paste0(tag, "-perfil-lambda.png")))
    ordenes <- if (cfg$tendencia) list(c(1, 0, 0), c(2, 0, 0), c(1, 0, 1)) else
      list(c(0, 1, 1), c(1, 1, 0), c(1, 1, 1))
    out$robustez <- robustez_lambda(z, ordenes, cfg$tendencia)
    # sensibilidad al jacobiano: con d = 1 la verosimilitud es la de la serie diferenciada
    if (cfg$orden_perfil[2] == 1)
      out$perfil_n1 <- perfil_lambda(z, cfg$orden_perfil, cfg$tendencia, desde = 2)
    ic <- pf$ic; lim <- pf$rejilla
    dentro <- (is.na(ic[["inf"]]) || cfg$lambda >= ic[["inf"]]) &&
              (is.na(ic[["sup"]]) || cfg$lambda <= ic[["sup"]])
    if (!dentro) warning("Serie ", cfg$id, ": lambda elegido fuera del IC del 95 %")
  }
  g <- boxcox_tr(z, cfg$lambda); out$g <- g

  # --- Seccion 4: orden de integracion ---
  out$varianzas <- tabla_varianzas(g)
  graficar_acf_diferencias(g, cfg$m_acf, paste0("Serie ", cfg$id),
                           file.path("figs", paste0(tag, "-acf-diferencias.png")))
  out$adf <- list(
    nivel     = adf_propia(g, cfg$spec_nivel),
    nivel_alt = adf_propia(g, cfg$spec_alt),
    nivel_n   = if (cfg$spec_nivel != "n") adf_propia(g, "n") else NULL,
    d1        = adf_propia(diff(g), "c"),
    d1_n      = adf_propia(diff(g), "n"),
    d2        = adf_propia(diff(g, differences = 2), "n"))
  # sensibilidad de la decision a los rezagos (k = 0..8)
  out$adf_sens <- do.call(rbind, lapply(0:8, function(k) {
    a <- adf_propia(g, cfg$spec_nivel, k = k)
    data.frame(k = k, tau = a$tau, critico_5 = a$vc[["5%"]], rechaza = a$rechaza)
  }))
  out$adf_ver <- rbind(verificar_adf(g, cfg$spec_nivel, out$adf$nivel$k),
                       verificar_adf(diff(g), "c", out$adf$d1$k))

  # W_t: serie estacionaria
  if (cfg$tendencia) {
    tt <- seq_len(n); out$ols_recta <- lm(g ~ tt); w <- as.numeric(residuals(out$ols_recta))
    # que pasa si se diferencia en lugar de quitar la recta
    out$sobrediff <- ajustar_modelo(z, c(1, 1, 1), cfg$lambda, constante = TRUE)
  } else {
    w <- diff(g)
    out$theta0 <- prueba_theta0(w, cfg$m_acf)
  }
  out$w <- w
  w_fechas <- if (cfg$tendencia) dat$fecha else dat$fecha[-1]
  out$w_fechas <- w_fechas

  # --- Seccion 5: identificacion ---
  graficar_acf_pacf(w, cfg$m_acf, file.path("figs", paste0(tag, "-acf-pacf-w.png")),
                    titulo = paste0("de W_t (serie ", cfg$id, ")"))
  out$acf_tabla <- tabla_acf_pacf(w, cfg$m_acf)
  out$eacf <- eacf_propia(w, ar.max = 7, ma.max = 13)
  out$eacf_ver <- tryCatch(verificar_eacf(w, 7, 13), error = function(e) list(error = conditionMessage(e)))

  # --- Seccion 6: estimacion y seleccion ---
  mods <- lapply(cfg$candidatos, function(pq)
    ajustar_modelo(z, c(pq[1], cfg$d, pq[2]), cfg$lambda, cfg$constante, cfg$tendencia, "ML"))
  names(mods) <- vapply(mods, function(m) m$nombre, character(1))
  out$modelos <- mods
  out$criterios <- criterios(mods)
  out$elegido <- mods[[cfg$elegido]]
  stopifnot(!is.null(out$elegido))
  crit <- out$criterios
  if (crit$modelo[which.min(crit$AIC_curso)] != cfg$elegido || crit$modelo[which.min(crit$SBC_curso)] != cfg$elegido)
    message("AVISO serie ", cfg$id, ": el modelo elegido no minimiza ambos criterios; revise la justificacion del informe")
  out$elegido_css <- ajustar_modelo(z, out$elegido$orden, cfg$lambda, cfg$constante, cfg$tendencia, "CSS")
  y_w <- if (cfg$tendencia) g else w            # serie sobre la que opera css_propio
  out$css_ver <- verificar_css(y_w, out$elegido$p, out$elegido$q, cfg$tendencia)
  # contraste automatico (DESPUES de la identificacion propia)
  out$auto <- tryCatch({
    au <- forecast::auto.arima(g, seasonal = FALSE, stepwise = FALSE, approximation = FALSE, ic = "aicc")
    list(orden = forecast::arimaorder(au), drift = any(names(coef(au)) %in% c("drift", "intercept")),
         coef = coef(au), aicc = au$aicc)
  }, error = function(e) list(error = conditionMessage(e)))
  if (cfg$tendencia) {
    out$auto_xreg <- tryCatch({
      au <- forecast::auto.arima(g, xreg = cbind(t = seq_len(n)), seasonal = FALSE, stepwise = FALSE,
                                 approximation = FALSE, ic = "aicc")
      list(orden = forecast::arimaorder(au), coef = coef(au), aicc = au$aicc)
    }, error = function(e) list(error = conditionMessage(e)))
  }

  # --- Seccion 7: validacion del modelo elegido ---
  el <- out$elegido
  out$raices <- raices_modelo(el)
  gl_t <- length(el$res_w) - el$M
  tb <- el$coef
  out$t_ar <- if (el$p > 0) { f <- tb[tb$coef == paste0("phi", el$p), ]; prueba_t(f$estimado, f$ee, gl_t) } else NULL
  out$t_ma <- if (el$q > 0) { f <- tb[tb$coef == paste0("theta", el$q), ]; prueba_t(f$estimado, f$ee, gl_t) } else NULL
  out$gl_t <- gl_t
  out$cor_est <- cov2cor(el$vcov)
  res <- el$res_w
  out$res_fechas <- if (cfg$d > 0) dat$fecha[-seq_len(cfg$d)] else dat$fecha
  graficar_residuos(res, out$res_fechas, cfg$m_lb, file.path("figs", paste0(tag, "-residuos.png")),
                    paste0("serie ", cfg$id, ", ", cfg$elegido))
  out$lb <- ljung_box_propia(res, cfg$m_lb, el$p + el$q)
  out$lb_ver <- verificar_ljung_box(res, cfg$m_lb, el$p + el$q)
  out$jb <- jarque_bera_propia(res)
  graficar_qq(res, file.path("figs", paste0(tag, "-qq.png")), paste0("serie ", cfg$id))
  out$sobreajuste <- sobreajuste(z, el)
  # Ljung-Box de todos los candidatos (para el ciclo completo)
  out$lb_cand <- do.call(rbind, lapply(mods, function(m)
    data.frame(modelo = m$nombre, Q = ljung_box_propia(m$res_w, cfg$m_lb, m$p + m$q)$Q,
               gl = cfg$m_lb - m$p - m$q,
               p = ljung_box_propia(m$res_w, cfg$m_lb, m$p + m$q)$p, stringsAsFactors = FALSE)))
  # Ljung-Box de los ordenes descartados en la identificacion (respaldo de la seccion 5b)
  out$lb_desc <- if (length(cfg$descartados)) do.call(rbind, lapply(cfg$descartados, function(pq) {
    m <- ajustar_modelo(z, c(pq[1], cfg$d, pq[2]), cfg$lambda, cfg$constante, cfg$tendencia, "ML")
    l <- ljung_box_propia(m$res_w, cfg$m_lb, m$p + m$q)
    data.frame(modelo = m$nombre, Q = l$Q, gl = l$gl, p = l$p, stringsAsFactors = FALSE)
  })) else NULL
  out
}

res <- lapply(config, analizar_serie)

# ---- Bono: verificaciones de las piezas propias en un solo lugar ----
res$verificaciones <- list(
  perfil = verificar_perfil(res$s2$dat$valor, c(0, 1, 1), FALSE, c(-0.5, 0, 1)),
  adf = do.call(rbind, lapply(res[c("s1", "s2", "s3")], function(r) r$adf_ver)),
  css = lapply(res[c("s1", "s2", "s3")], function(r) r$css_ver),
  eacf = lapply(res[c("s1", "s2", "s3")], function(r)
    if (!is.null(r$eacf_ver$error)) r$eacf_ver$error else
      c(max_dif = r$eacf_ver$max_dif, simbolos_iguales = r$eacf_ver$simbolos_iguales)),
  ljung_box = do.call(rbind, lapply(res[c("s1", "s2", "s3")], function(r) r$lb_ver)))

res$tiempo_segundos <- as.numeric(difftime(Sys.time(), t_ini, units = "secs"))
saveRDS(res, "analisis/resultados.rds")
writeLines(capture.output(sessionInfo()), "sesion-info.txt")

# ---- Rellena en README.md la tabla de resultados, los paquetes y el tiempo observado ----
# (entre marcas <!-- X:INICIO --> y <!-- X:FIN -->; si el README no existe, no hace nada)
actualizar_readme <- function(res, archivo = "README.md") {
  if (!file.exists(archivo)) return(invisible(FALSE))
  txt <- readLines(archivo, encoding = "UTF-8")
  reemplazar <- function(txt, marca, nuevo) {
    i <- grep(paste0("<!-- ", marca, ":INICIO -->"), txt, fixed = TRUE)
    j <- grep(paste0("<!-- ", marca, ":FIN -->"), txt, fixed = TRUE)
    if (length(i) != 1 || length(j) != 1 || j < i) return(txt)
    c(txt[seq_len(i)], nuevo, txt[j:length(txt)])
  }
  filas <- vapply(c("s1", "s2", "s3"), function(s) {
    r <- res[[s]]; cfg <- r$cfg; el <- r$elegido
    cr <- r$criterios[r$criterios$modelo == el$nombre, ]
    const <- if (cfg$tendencia) "recta (b0, b1)" else if (cfg$constante) "si (theta0)" else "no (theta0 = 0)"
    sprintf("| %d | %s | %d | %s | %s | %s | %s | %s | %s |", cfg$id, fmt(cfg$lambda, 0), el$d, const,
            el$nombre, fmt(el$sigma2, 5), fmt(cr$AIC_curso, 2), fmt(cr$SBC_curso, 2), fmt(r$lb$p, 4))
  }, character(1))
  tabla <- c("| Serie | lambda | d | Constante | Modelo elegido | sigma^2 (ML exacta) | AIC (curso) | SBC (curso) | Valor p Ljung-Box |",
             "|---|---|---|---|---|---|---|---|---|", unname(filas), "")
  txt <- reemplazar(txt, "RESUMEN", tabla)
  vers <- vapply(c("urca", "TSA", "forecast", "knitr", "rmarkdown"), function(p)
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "no instalado", character(1))
  txt <- reemplazar(txt, "VERSIONES", c(paste0("- R ", getRversion(), "; ", paste(names(vers), vers, collapse = "; "), "."), ""))
  txt <- reemplazar(txt, "TIEMPO", c(sprintf("- Tiempo de ejecucion observado de `analisis/correr-todo.R`: %d segundos.", round(res$tiempo_segundos)), ""))
  writeLines(txt, archivo, useBytes = TRUE)
  invisible(TRUE)
}
actualizar_readme(res)
cat("Listo en", round(res$tiempo_segundos), "segundos. Resultados en analisis/resultados.rds y figs/\n")
