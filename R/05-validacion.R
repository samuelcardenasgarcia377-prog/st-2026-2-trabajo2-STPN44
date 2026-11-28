# 05-validacion.R -- raices, Ljung-Box, normalidad, sobreajuste y el formato de seis
# elementos con el que se presenta toda prueba de hipotesis.

# ---- Raices de phi(B) y theta(B) (convencion del curso) -------------------------
# phi(B) = 1 - phi1 B - ... ; theta(B) = 1 - theta1 B - ... (theta = -ma de arima)
raices_modelo <- function(mod) {
  co <- coef(mod$modelo)
  ar <- co[grepl("^ar", names(co))]; ma <- co[grepl("^ma", names(co))]
  una <- function(pol, nombre) {
    if (length(pol) == 1) return(NULL)
    r <- polyroot(pol)
    data.frame(polinomio = nombre, raiz = sprintf("%.3f%+.3fi", Re(r), Im(r)),
               modulo = Mod(r), stringsAsFactors = FALSE)
  }
  rbind(una(c(1, -unname(ar)), "phi(B)"), una(c(1, unname(ma)), "theta(B)"))
}

# ---- Ljung y Box (propia, con m - fitdf grados de libertad) --------------------
ljung_box_propia <- function(res, m, fitdf) {
  n <- length(res)
  r <- acf(res, lag.max = m, plot = FALSE)$acf[-1]
  Q <- n * (n + 2) * sum(r^2 / (n - seq_len(m)))
  gl <- m - fitdf
  list(Q = Q, gl = gl, p = pchisq(Q, gl, lower.tail = FALSE), m = m, n = n,
       crit = qchisq(0.95, gl))
}

# Verificacion (bono): contra Box.test(..., type = "Ljung-Box", fitdf = p + q)
verificar_ljung_box <- function(res, m, fitdf) {
  a <- ljung_box_propia(res, m, fitdf)
  b <- Box.test(res, lag = m, type = "Ljung-Box", fitdf = fitdf)
  data.frame(m = m, fitdf = fitdf, Q_propio = a$Q, Q_Box.test = unname(b$statistic),
             p_propio = a$p, p_Box.test = b$p.value,
             coincide = isTRUE(all.equal(a$Q, unname(b$statistic), tolerance = 1e-8)) &&
                        isTRUE(all.equal(a$p, b$p.value, tolerance = 1e-8)))
}

# ---- Jarque y Bera ----------------------------------------------------------------
jarque_bera_propia <- function(res) {
  n <- length(res); x <- res - mean(res)
  s2 <- mean(x^2)
  asim <- mean(x^3) / s2^1.5
  curt <- mean(x^4) / s2^2
  JB <- n / 6 * (asim^2 + (curt - 3)^2 / 4)
  list(asimetria = asim, curtosis = curt, JB = JB, p = pchisq(JB, 2, lower.tail = FALSE),
       n = n, crit = qchisq(0.95, 2))
}

# ---- Prueba t de un coeficiente ------------------------------------------------------
prueba_t <- function(est, ee, gl) {
  t <- est / ee
  list(est = est, ee = ee, t = t, gl = gl, p = 2 * pt(-abs(t), gl), crit = qt(0.975, gl))
}

# ---- Sobreajuste: un AR mas y, por separado, un MA mas ------------------------------
sobreajuste <- function(z, mod) {
  una <- function(orden_nuevo, nombre_coef) {
    m2 <- tryCatch(suppressWarnings(
      ajustar_modelo(z, orden_nuevo, mod$lambda, mod$constante, mod$tendencia, "ML")),
      error = function(e) NULL)
    if (is.null(m2)) return(NULL)
    fila <- m2$coef[m2$coef$coef == nombre_coef, ]
    gl <- length(m2$res_w) - m2$M
    pt_ <- prueba_t(fila$estimado, fila$ee, gl)
    list(modelo = m2$nombre, coef = nombre_coef, estimado = fila$estimado, ee = fila$ee,
         t = pt_$t, gl = gl, p = pt_$p, crit = pt_$crit, sigma2 = m2$sigma2,
         loglik = m2$loglik, ajuste = m2)
  }
  list(ar_mas = una(c(mod$p + 1, mod$d, mod$q), paste0("phi", mod$p + 1)),
       ma_mas = una(c(mod$p, mod$d, mod$q + 1), paste0("theta", mod$q + 1)))
}

# ---- Formato de seis elementos --------------------------------------------------------
reporte_prueba <- function(titulo, h0, h1, estadistico, region, observado, decision, lectura) {
  paste0("**", titulo, "**\n\n",
         "1. *Hip\u00f3tesis.* ", h0, "; ", h1, ".\n",
         "2. *Estad\u00edstico y distribuci\u00f3n bajo $H_0$.* ", estadistico, "\n",
         "3. *Regi\u00f3n de rechazo al 5 %.* ", region, "\n",
         "4. *Valor observado y valor p.* ", observado, "\n",
         "5. *Decisi\u00f3n.* ", decision, "\n",
         "6. *Lectura.* ", lectura, "\n\n")
}

texto_adf <- function(a, titulo, serie_txt, lectura_rechaza, lectura_no_rechaza) {
  extra <- switch(a$tipo, n = "", c = " (con constante)", ct = " (con constante y tendencia)")
  mod <- switch(a$tipo,
    n  = "$\\Delta y_t=\\gamma y_{t-1}+\\sum_{j=1}^{k}\\phi_j\\Delta y_{t-j}+e_t$",
    c  = "$\\Delta y_t=\\alpha+\\gamma y_{t-1}+\\sum_{j=1}^{k}\\phi_j\\Delta y_{t-j}+e_t$",
    ct = "$\\Delta y_t=\\alpha+\\delta t+\\gamma y_{t-1}+\\sum_{j=1}^{k}\\phi_j\\Delta y_{t-j}+e_t$")
  crit_txt <- sprintf("%s, n efectivo = %d: 1 %%: %s; 5 %%: %s; 10 %%: %s",
                      nombre_tau(a$tipo), a$N, fmt(a$vc[["1%"]], 2), fmt(a$vc[["5%"]], 2),
                      fmt(a$vc[["10%"]], 2))
  reporte_prueba(
    titulo = paste0("Dickey y Fuller aumentada", extra, ": ", serie_txt),
    h0 = "$H_0:\\ \\gamma=0$ (ra\u00edz unitaria en la serie)",
    h1 = "$H_1:\\ \\gamma<0$ (estacionaria, alrededor de la parte determinista incluida)",
    estadistico = sprintf(paste0("regresi\u00f3n %s; $\\tau=\\hat\\gamma/\\mathrm{ee}(\\hat\\gamma)$, cuya distribuci\u00f3n bajo ",
      "$H_0$ no es normal ni t de Student: sus valores cr\u00edticos salen de la tabla de Dickey y Fuller ",
      "(Fuller, 1976, tabla 8.5.2) para la especificaci\u00f3n usada (%s). Rezagos $k=%d$ elegidos por %s ",
      "(k m\u00e1ximo de Schwert = %d)."),
      mod, nombre_tau(a$tipo), a$k, if (a$criterio == "fijo") "valor fijado" else a$criterio, a$kmax),
    region = sprintf("rechazar $H_0$ si $\\tau<%s$ (valores cr\u00edticos \u2014 %s).",
                     fmt(a$vc[["5%"]], 2), crit_txt),
    observado = sprintf("$\\tau=%s$; la tabla no da un valor p exacto: por los cr\u00edticos, %s.",
                        fmt(a$tau, 3), bracket_p(a)),
    decision = if (a$rechaza) "se rechaza $H_0$ al 5 %." else "no se rechaza $H_0$ al 5 %.",
    lectura = if (a$rechaza) lectura_rechaza else lectura_no_rechaza)
}

texto_t <- function(titulo, parametro, t, extra_gl = NULL, lectura_sig, lectura_nosig,
                    nota_dist = "") {
  rechaza <- abs(t$t) > t$crit
  reporte_prueba(
    titulo = titulo,
    h0 = sprintf("$H_0:\\ %s=0$", parametro),
    h1 = sprintf("$H_1:\\ %s\\neq0$", parametro),
    estadistico = sprintf("$t=\\hat{%s}/\\mathrm{ee}(\\hat{%s})\\sim t_{%d}$ bajo $H_0$%s.",
                          parametro, parametro, t$gl, nota_dist),
    region = sprintf("rechazar $H_0$ si $|t|>t_{0{,}975;%d}=%s$.", t$gl, fmt(t$crit, 3)),
    observado = sprintf("estimaci\u00f3n %s, error est\u00e1ndar %s, $t=%s$, valor p = %s.",
                        fmt(t$est, 4), fmt(t$ee, 4), fmt(t$t, 3), fmt(t$p, 4)),
    decision = if (rechaza) "se rechaza $H_0$ al 5 %." else "no se rechaza $H_0$ al 5 %.",
    lectura = if (rechaza) lectura_sig else lectura_nosig)
}

texto_lb <- function(lb, fitdf, serie_txt, lectura_ok, lectura_mal) {
  rechaza <- lb$Q > lb$crit
  reporte_prueba(
    titulo = paste0("Ljung y Box: ", serie_txt),
    h0 = "$H_0:\\ \\rho_1(a)=\\cdots=\\rho_m(a)=0$ (los errores son ruido blanco)",
    h1 = "$H_1:\\ $ alg\u00fan $\\rho_k(a)\\neq0$, $k\\le m$",
    estadistico = sprintf("$Q=n(n+2)\\sum_{k=1}^{m}\\hat r_k^2/(n-k)\\sim\\chi^2_{m-p-q}$ bajo $H_0$, con $m=%d$ y $p+q=%d$ coeficientes ARMA, es decir %d grados de libertad.",
                          lb$m, fitdf, lb$gl),
    region = sprintf("rechazar $H_0$ si $Q>\\chi^2_{0{,}95;%d}=%s$.", lb$gl, fmt(lb$crit, 3)),
    observado = sprintf("$n=%d$, $Q=%s$, valor p = %s.", lb$n, fmt(lb$Q, 3), fmt(lb$p, 4)),
    decision = if (rechaza) "se rechaza $H_0$ al 5 %." else "no se rechaza $H_0$ al 5 %.",
    lectura = if (rechaza) lectura_mal else lectura_ok)
}

texto_jb <- function(jb, serie_txt, lectura) {
  rechaza <- jb$JB > jb$crit
  reporte_prueba(
    titulo = paste0("Jarque y Bera: ", serie_txt),
    h0 = "$H_0:\\ $ asimetr\u00eda $=0$ y curtosis $=3$ (errores normales)",
    h1 = "$H_1:\\ $ asimetr\u00eda $\\neq0$ o curtosis $\\neq3$",
    estadistico = "$JB=\\frac{n}{6}\\left(\\hat S^2+\\frac{(\\hat K-3)^2}{4}\\right)\\sim\\chi^2_{2}$ bajo $H_0$.",
    region = sprintf("rechazar $H_0$ si $JB>\\chi^2_{0{,}95;2}=%s$.", fmt(jb$crit, 3)),
    observado = sprintf("$n=%d$, asimetr\u00eda %s, curtosis %s, $JB=%s$, valor p = %s.",
                        jb$n, fmt(jb$asimetria, 3), fmt(jb$curtosis, 3), fmt(jb$JB, 3), fmt(jb$p, 4)),
    decision = if (rechaza) "se rechaza $H_0$ al 5 %." else "no se rechaza $H_0$ al 5 %.",
    lectura = lectura)
}

texto_theta0 <- function(th, serie_txt, unidad_txt, lectura_sig, lectura_nosig) {
  rechaza <- abs(th$t) > th$crit
  reporte_prueba(
    titulo = paste0("Prueba t de la media de la serie diferenciada: ", serie_txt),
    h0 = "$H_0:\\ \\theta_0=\\mu_W=0$",
    h1 = "$H_1:\\ \\theta_0\\neq0$",
    estadistico = sprintf("$t=\\bar W/\\mathrm{ee}(\\bar W)$ con $\\mathrm{ee}^2(\\bar W)=\\frac{\\hat\\gamma_0}{n}\\left[1+2\\sum_{k=1}^{m}(1-k/n)\\hat r_k\\right]$, $m=%d$; aproximadamente $t_{%d}$ bajo $H_0$.",
                          th$m, th$gl),
    region = sprintf("rechazar $H_0$ si $|t|>t_{0{,}975;%d}=%s$.", th$gl, fmt(th$crit, 3)),
    observado = sprintf("$\\bar W=%s$ (%s), ee con autocorrelaci\u00f3n = %s (ee ingenuo %s), $t=%s$, valor p = %s.",
                        fmt(th$media, 4), unidad_txt, fmt(th$ee, 4), fmt(th$ee_ingenuo, 4),
                        fmt(th$t, 3), fmt(th$p, 4)),
    decision = if (rechaza) "se rechaza $H_0$ al 5 %." else "no se rechaza $H_0$ al 5 %.",
    lectura = if (rechaza) lectura_sig else lectura_nosig)
}

# ---- Graficos de residuos --------------------------------------------------------------
graficar_residuos <- function(res, fechas, m, archivo, titulo) {
  n <- length(res)
  png(archivo, width = 1500, height = 1000, res = 150)
  layout(matrix(c(1, 1, 2, 3), 2, 2, byrow = TRUE))
  par(mar = c(4.5, 4.5, 3, 1))
  plot(fechas, res, type = "l", col = "#1f4e79", xlab = "Fecha",
       ylab = "Residuo estandarizado (innovaci\u00f3n)", main = paste("Residuos:", titulo))
  abline(h = 0, col = "grey40")
  a <- acf(res, lag.max = m, plot = FALSE)$acf[-1]
  p <- pacf(res, lag.max = m, plot = FALSE)$acf[, 1, 1]
  b <- 1.96 / sqrt(n)
  plot(1:m, a, type = "h", lwd = 2, ylim = c(-0.5, 0.5), xlab = "Rezago", ylab = "ACF",
       main = "ACF de los residuos"); abline(h = 0); abline(h = c(-b, b), lty = 2, col = "blue")
  plot(1:m, p, type = "h", lwd = 2, ylim = c(-0.5, 0.5), xlab = "Rezago", ylab = "PACF",
       main = "PACF de los residuos"); abline(h = 0); abline(h = c(-b, b), lty = 2, col = "blue")
  invisible(dev.off())
}

graficar_qq <- function(res, archivo, titulo) {
  png(archivo, width = 900, height = 800, res = 150)
  par(mar = c(4.5, 4.5, 3, 1))
  qqnorm(res, main = paste("Gr\u00e1fico cuantil-cuantil:", titulo), pch = 19, col = "#1f4e79")
  qqline(res, col = "#c0392b", lwd = 2)
  invisible(dev.off())
}
