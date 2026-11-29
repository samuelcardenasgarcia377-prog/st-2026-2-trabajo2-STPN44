# 02-integracion.R -- diferencias, tabla de varianzas, prueba de Dickey y Fuller
# aumentada (implementacion propia en R base), valores criticos y prueba de theta0.

diferenciar <- function(g, d) if (d == 0) g else diff(g, differences = d)

# Varianza muestral y r1 de g, nabla g y nabla^2 g
tabla_varianzas <- function(g) {
  do.call(rbind, lapply(0:2, function(d) {
    x <- diferenciar(g, d)
    data.frame(d = d, n = length(x), varianza = var(x),
               r1 = acf(x, lag.max = 1, plot = FALSE)$acf[2])
  }))
}

graficar_acf_diferencias <- function(g, m, titulo, archivo) {
  png(archivo, width = 1500, height = 600, res = 150)
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  nom <- c("g(Z)", "primera diferencia", "segunda diferencia")
  for (d in 0:2) {
    x <- diferenciar(g, d); n <- length(x)
    a <- acf(x, lag.max = m, plot = FALSE)$acf[-1]
    plot(1:m, a, type = "h", lwd = 2, ylim = c(-1, 1), xlab = "Rezago",
         ylab = "ACF muestral", main = paste0(titulo, ": ", nom[d + 1]), cex.main = 0.9)
    abline(h = 0); abline(h = c(-1, 1) * 1.96 / sqrt(n), lty = 2, col = "blue")
  }
  invisible(dev.off())
}

# ---- Valores criticos de Dickey y Fuller (Fuller, 1976, Tabla 8.5.2) -----------
# tipo: "n" (sin constante, tau), "c" (con constante, tau_mu), "ct" (constante y
# tendencia, tau_tau). Se interpola linealmente en 1/n entre los tamanos de la tabla.
vc_df <- function(tipo, n, nivel = 0.05) {
  tam <- c(25, 50, 100, 250, 500, Inf)
  tab <- list(
    n  = list(`0.01` = c(-2.66, -2.62, -2.60, -2.58, -2.58, -2.58),
              `0.05` = c(-1.95, -1.95, -1.95, -1.95, -1.95, -1.95),
              `0.10` = c(-1.60, -1.61, -1.61, -1.62, -1.62, -1.62)),
    c  = list(`0.01` = c(-3.75, -3.58, -3.51, -3.46, -3.44, -3.43),
              `0.05` = c(-3.00, -2.93, -2.89, -2.88, -2.87, -2.86),
              `0.10` = c(-2.63, -2.60, -2.58, -2.57, -2.57, -2.57)),
    ct = list(`0.01` = c(-4.38, -4.15, -4.04, -3.99, -3.98, -3.96),
              `0.05` = c(-3.60, -3.50, -3.45, -3.43, -3.42, -3.41),
              `0.10` = c(-3.24, -3.18, -3.15, -3.13, -3.13, -3.12))
  )
  y <- tab[[tipo]][[sprintf("%.2f", nivel)]]
  approx(x = 1 / tam, y = y, xout = 1 / n)$y
}

nombre_tau <- function(tipo) c(n = "tau (sin constante)", c = "tau_mu (con constante)",
                               ct = "tau_tau (constante y tendencia)")[[tipo]]

# ---- Regresion de Dickey y Fuller aumentada ------------------------------------
#   Delta y_t = [a] + [b t] + gamma y_{t-1} + sum_{j=1}^k phi_j Delta y_{t-j} + e_t
# k0 >= k fija cuantas observaciones iniciales se descartan, para comparar los
# criterios de informacion de distintos k en una MISMA muestra.
adf_ajuste <- function(y, tipo, k, k0 = k) {
  n <- length(y); dy <- diff(y); s <- (k0 + 1):(n - 1)
  X <- matrix(y[s], ncol = 1)
  if (k > 0) for (j in 1:k) X <- cbind(X, dy[s - j])
  if (tipo %in% c("c", "ct")) X <- cbind(X, 1)
  if (tipo == "ct") X <- cbind(X, s)
  resp <- dy[s]
  XtXi <- solve(crossprod(X))
  b <- XtXi %*% crossprod(X, resp)
  e <- resp - X %*% b
  N <- length(resp); npar <- ncol(X)
  s2 <- sum(e^2) / (N - npar)
  ee <- sqrt(s2 * diag(XtXi))
  list(gamma = b[1], ee = ee[1], tau = b[1] / ee[1], N = N, npar = npar,
       rss = sum(e^2), coef = drop(b), residuos = drop(e))
}

# Prueba con seleccion de rezagos (k fijo si se da k; si no, AIC o BIC con k_max de
# Schwert = floor(12 (n/100)^(1/4)) y muestra comun).
adf_propia <- function(y, tipo = c("n", "c", "ct"), k = NULL,
                       kmax = floor(12 * (length(y) / 100)^0.25), criterio = c("AIC", "BIC")) {
  tipo <- match.arg(tipo); criterio <- match.arg(criterio)
  ic <- NULL
  if (is.null(k)) {
    ic <- vapply(0:kmax, function(kk) {
      a <- adf_ajuste(y, tipo, kk, k0 = kmax)
      pen <- if (criterio == "AIC") 2 * a$npar else a$npar * log(a$N)
      a$N * log(a$rss / a$N) + pen
    }, numeric(1))
    k <- (0:kmax)[which.min(ic)]
  }
  a <- adf_ajuste(y, tipo, k)
  a$k <- k; a$kmax <- kmax; a$tipo <- tipo; a$criterio <- if (is.null(ic)) "fijo" else criterio
  a$ic <- ic
  a$vc <- c(`1%` = vc_df(tipo, a$N, 0.01), `5%` = vc_df(tipo, a$N, 0.05),
            `10%` = vc_df(tipo, a$N, 0.10))
  a$rechaza <- a$tau < a$vc[["5%"]]
  a
}

# Ubica el estadistico respecto a los valores criticos (la tabla de Dickey y Fuller
# no da un valor p exacto)
bracket_p <- function(a) {
  if (a$tau < a$vc[["1%"]]) "p < 0,01" else if (a$tau < a$vc[["5%"]]) "0,01 < p < 0,05"
  else if (a$tau < a$vc[["10%"]]) "0,05 < p < 0,10" else "p > 0,10"
}

# Verificacion (bono): mismo tau que urca::ur.df con la misma especificacion y rezagos
verificar_adf <- function(y, tipo, k) {
  a <- adf_propia(y, tipo, k = k)
  tp <- c(n = "none", c = "drift", ct = "trend")[[tipo]]
  u <- urca::ur.df(y, type = tp, lags = k, selectlags = "Fixed")
  tau_urca <- u@teststat[1, 1]
  data.frame(tipo = tipo, rezagos = k, tau_propio = a$tau, tau_urca = unname(tau_urca),
             coincide = isTRUE(all.equal(unname(a$tau), unname(tau_urca), tolerance = 1e-8)))
}

# ---- Prueba t de la media de la serie diferenciada (theta0) --------------------
# Var(Wbar) = (g0 / n) * (1 + 2 sum_{k=1}^{m} (1 - k/n) r_k): error estandar que
# tiene en cuenta la autocorrelacion; el parametro m es el rezago hasta donde se
# acumula la autocorrelacion muestral (el mismo m de la ACF).
prueba_theta0 <- function(w, m) {
  n <- length(w)
  r <- acf(w, lag.max = m, plot = FALSE)$acf[-1]
  g0 <- mean((w - mean(w))^2)
  v <- g0 / n * (1 + 2 * sum((1 - seq_len(m) / n) * r))
  ee <- sqrt(v)
  est <- mean(w)
  list(media = est, ee = ee, ee_ingenuo = sd(w) / sqrt(n), t = est / ee, gl = n - 1,
       p = 2 * pt(-abs(est / ee), n - 1), n = n, m = m, crit = qt(0.975, n - 1))
}
