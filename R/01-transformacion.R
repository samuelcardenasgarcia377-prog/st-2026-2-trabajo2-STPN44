# 01-transformacion.R -- Box y Cox, perfil de verosimilitud de lambda y
# relacion dispersion-nivel por bloques.

# g(z) = (z^lambda - 1)/lambda, log(z) si lambda = 0. Por convencion, lambda = 1
# devuelve z sin cambios (la resta de 1 solo desplaza el nivel); asi tambien
# funciona con series con valores no positivos, para las que Box-Cox no aplica.
boxcox_tr <- function(z, lambda) {
  if (lambda == 1) return(z)
  if (any(z <= 0)) stop("boxcox_tr(): la familia de Box y Cox exige z > 0 cuando lambda != 1")
  if (abs(lambda) < 1e-10) log(z) else (z^lambda - 1) / lambda
}

boxcox_inv <- function(g, lambda) {
  if (lambda == 1) return(g)
  if (abs(lambda) < 1e-10) exp(g) else (lambda * g + 1)^(1 / lambda)
}

# Perfil de log-verosimilitud de lambda INCLUYENDO el jacobiano:
#   l(lambda) = loglik_ARIMA(g_lambda(z)) + (lambda - 1) * sum(log z_t)
# La verosimilitud de la serie transformada se calcula con arima(..., method = "ML")
# (exacta). Con d = 1 arima() usa la verosimilitud de la serie diferenciada.
# Con tendencia = TRUE el modelo es recta + ARMA (orden con d = 0).
# desde: primera observacion que entra en la suma del jacobiano. desde = 1 (por defecto)
# suma las n observaciones; desde = 2 solo tiene sentido con d = 1 (la verosimilitud de
# arima() es la de la serie diferenciada, que no incluye a Z_1) y se usa como sensibilidad.
perfil_lambda <- function(z, orden, tendencia = FALSE,
                          rejilla = seq(-2, 3, by = 0.05), nivel = 0.95, desde = 1) {
  if (any(z <= 0)) stop("perfil_lambda(): la familia de Box y Cox exige z > 0")
  n <- length(z); tt <- seq_len(n); sl <- sum(log(z[desde:n]))
  ll_fun <- function(l) {
    g <- boxcox_tr(z, l)
    m <- tryCatch({
      if (tendencia) {
        arima(g, order = orden, xreg = cbind(t = tt), include.mean = TRUE, method = "ML")
      } else {
        arima(g, order = orden, method = "ML")
      }
    }, error = function(e) NULL)
    if (is.null(m)) NA_real_ else m$loglik + (l - 1) * sl
  }
  llf <- function(l) suppressWarnings(ll_fun(l))
  ll <- vapply(rejilla, llf, numeric(1))
  i <- which.max(ll)
  lo <- rejilla[max(i - 1, 1)]; hi <- rejilla[min(i + 1, length(rejilla))]
  if (hi > lo) {
    opt <- optimize(llf, interval = c(lo, hi), maximum = TRUE)
    lam_hat <- opt$maximum; ll_max <- opt$objective
  } else {
    lam_hat <- rejilla[i]; ll_max <- ll[i]
  }
  corte <- ll_max - qchisq(nivel, 1) / 2
  g0 <- function(l) llf(l) - corte
  extremo <- function(a, b) {
    ga <- tryCatch(g0(a), error = function(e) NA_real_)
    gb <- tryCatch(g0(b), error = function(e) NA_real_)
    if (is.na(ga) || is.na(gb) || ga * gb > 0) return(NA_real_)
    uniroot(g0, c(a, b))$root
  }
  inf <- extremo(rejilla[1], lam_hat)
  sup <- extremo(lam_hat, rejilla[length(rejilla)])
  list(perfil = data.frame(lambda = rejilla, loglik = ll),
       lambda_hat = lam_hat, loglik_max = ll_max, corte = corte,
       ic = c(inf = inf, sup = sup), orden = orden, tendencia = tendencia, desde = desde,
       rejilla = range(rejilla))
}

# lambda_hat con otros modelos (robustez de la eleccion del modelo del perfil)
robustez_lambda <- function(z, ordenes, tendencia = FALSE) {
  do.call(rbind, lapply(ordenes, function(o) {
    r <- perfil_lambda(z, o, tendencia, rejilla = seq(-2, 3, by = 0.1))
    data.frame(modelo = sprintf("ARIMA(%d,%d,%d)", o[1], o[2], o[3]),
               lambda_hat = r$lambda_hat, ic_inf = r$ic[["inf"]], ic_sup = r$ic[["sup"]])
  }))
}

# Desviacion estandar de la primera diferencia contra nivel medio en bloques
# consecutivos de igual tamano b (se descartan las primeras n mod b observaciones
# SOLO para este diagnostico). Pendiente en escala log-log: lambda = 1 - pendiente.
bloques_sd_nivel <- function(z, b) {
  n <- length(z); r <- n %% b
  zz <- z[(r + 1):n]; K <- length(zz) %/% b
  idx <- split(seq_along(zz), rep(seq_len(K), each = b))
  media <- vapply(idx, function(i) mean(zz[i]), numeric(1))
  sdd <- vapply(idx, function(i) sd(diff(zz[i])), numeric(1))
  out <- list(bloques = data.frame(media = media, sd_dif = sdd), b = b, K = K,
              descartadas = r)
  if (any(media <= 0)) { out$aplica <- FALSE; return(out) }
  aj <- lm(log(sdd) ~ log(media))
  cf <- summary(aj)$coefficients
  out$aplica <- TRUE
  out$pendiente <- cf[2, 1]; out$ee <- cf[2, 2]
  out$lambda_impl <- 1 - cf[2, 1]
  out$ajuste <- aj
  out
}

graficar_bloques <- function(bl, titulo, archivo) {
  png(archivo, width = 1100, height = 800, res = 150)
  par(mar = c(5, 4.8, 3.2, 1))
  x <- log(bl$bloques$media); y <- log(bl$bloques$sd_dif)
  plot(x, y, pch = 19, col = "#1f4e79", main = titulo,
       xlab = "ln(nivel medio del bloque)",
       ylab = "ln(desv. est. de la primera diferencia)")
  abline(bl$ajuste, col = "#c0392b", lwd = 2)
  legend("topleft", bty = "n", cex = 0.9,
         legend = sprintf("pendiente = %.2f (ee %.2f) => lambda = 1 - pendiente = %.2f",
                          bl$pendiente, bl$ee, bl$lambda_impl))
  invisible(dev.off())
}

graficar_perfil <- function(pf, elegido, titulo, archivo) {
  png(archivo, width = 1100, height = 800, res = 150)
  par(mar = c(5, 4.8, 3.2, 1))
  plot(pf$perfil$lambda, pf$perfil$loglik, type = "l", lwd = 2, col = "#1f4e79",
       xlab = expression(lambda), ylab = "log-verosimilitud perfil (con jacobiano)",
       main = titulo)
  abline(h = pf$corte, lty = 2, col = "grey40")
  abline(v = pf$lambda_hat, lty = 3, col = "#c0392b")
  abline(v = elegido, lty = 1, col = "#27ae60")
  legend("bottomright", bty = "n", cex = 0.8,
         legend = c("m\u00e1ximo", "corte del IC 95 %", "valor elegido"),
         col = c("#c0392b", "grey40", "#27ae60"), lty = c(3, 2, 1))
  invisible(dev.off())
}

# Verificacion (bono): el perfil en tres valores de lambda frente a arima() + jacobiano
verificar_perfil <- function(z, orden, tendencia = FALSE, lambdas = c(-0.5, 0, 1)) {
  n <- length(z); tt <- seq_len(n)
  do.call(rbind, lapply(lambdas, function(l) {
    g <- if (l == 0) log(z) else if (l == 1) z else (z^l - 1) / l
    m <- if (tendencia) arima(g, order = orden, xreg = cbind(t = tt), method = "ML")
         else arima(g, order = orden, method = "ML")
    jac <- sum((l - 1) * log(z))
    ref <- m$loglik + jac
    pf <- perfil_lambda(z, orden, tendencia, rejilla = c(l - 0.1, l, l + 0.1))
    propio <- pf$perfil$loglik[2]
    data.frame(lambda = l, loglik_arima = m$loglik, jacobiano = jac,
               arima_mas_jacobiano = ref, perfil_propio = propio,
               coincide = isTRUE(all.equal(ref, propio, tolerance = 1e-6)))
  }))
}
