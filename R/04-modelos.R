# 04-modelos.R -- estimacion, criterios de informacion y CSS propio.
#
# Convencion de signos. stats::arima() escribe el modelo como
#   (1 - ar1 B - ...)(1-B)^d y_t = (1 + ma1 B + ...) a_t ,
# mientras que el curso escribe theta(B) = 1 - theta1 B - ... - thetaq B^q.
# Por eso theta_i(curso) = - ma_i(arima); los coeficientes AR no cambian de signo.
# Las tablas que devuelve ajustar_modelo() ya estan en la convencion del curso.

nombre_modelo <- function(p, d, q, tendencia = FALSE) {
  base <- sprintf("ARIMA(%d,%d,%d)", p, d, q)
  if (tendencia) paste(base, "+ recta") else base
}

# z: serie en su escala ORIGINAL; orden = c(p, d, q); d en {0, 1}.
#  - tendencia = TRUE: g(Z_t) = b0 + b1 t + W_t con phi(B) W_t = theta(B) a_t (d = 0).
#  - d = 1 y constante = TRUE: theta0 = deriva (media de la serie diferenciada).
#  - d = 0, tendencia = FALSE y constante = TRUE: media constante.
# metodo: "ML" (verosimilitud exacta) o "CSS" (verosimilitud condicional).
ajustar_modelo <- function(z, orden, lambda, constante, tendencia = FALSE, metodo = "ML") {
  stopifnot(length(orden) == 3, metodo %in% c("ML", "CSS"), orden[2] %in% c(0, 1))
  p <- orden[1]; d <- orden[2]; q <- orden[3]
  if (tendencia && d > 0) stop("ajustar_modelo(): la recta se combina con d = 0")
  n <- length(z); tt <- seq_len(n)
  g <- boxcox_tr(z, lambda)
  if (tendencia) {
    m <- arima(g, order = c(p, 0, q), xreg = cbind(t = tt), include.mean = TRUE, method = metodo)
  } else if (d == 0) {
    m <- arima(g, order = c(p, 0, q), include.mean = constante, method = metodo)
  } else if (constante) {
    m <- arima(g, order = c(p, 1, q), xreg = cbind(theta0 = tt), method = metodo)
  } else {
    m <- arima(g, order = c(p, 1, q), method = metodo)
  }
  co <- coef(m); V <- m$var.coef
  ee <- sqrt(diag(V))
  es_ma <- grepl("^ma", names(co))
  est <- ifelse(es_ma, -co, co)
  li <- ifelse(es_ma, -(co + 1.96 * ee), co - 1.96 * ee)
  ls <- ifelse(es_ma, -(co - 1.96 * ee), co + 1.96 * ee)
  nom <- names(co)
  nom <- sub("^ma", "theta", nom); nom <- sub("^ar", "phi", nom)
  nom[nom == "intercept"] <- if (tendencia) "beta0" else "mu"
  nom[nom == "t"] <- "beta1"
  tabla <- data.frame(coef = nom, estimado = unname(est), ee = unname(ee),
                      li95 = unname(li), ls95 = unname(ls), stringsAsFactors = FALSE)
  r <- as.numeric(residuals(m))
  res_w <- if (d > 0) r[-seq_len(d)] else r
  list(modelo = m, coef = tabla, sigma2 = m$sigma2, vcov = V, residuos = r,
       res_w = res_w, loglik = m$loglik, orden = orden, p = p, d = d, q = q,
       lambda = lambda, constante = constante, tendencia = tendencia,
       metodo = metodo, n = n, M = length(co),
       nombre = nombre_modelo(p, d, q, tendencia))
}

# Comparacion con la regla del curso: misma muestra comun de N residuos (se descartan
# los primeros pmax residuos de la serie estacionaria W en TODOS los candidatos, de modo
# que la recursion arranca en el mismo t, el que exige el mayor p),
#   sigma2_a = S*/N,  AIC = N ln sigma2_a + 2M,  SBC = N ln sigma2_a + M ln N,
# con M el numero de parametros sin contar sigma2 (incluye constante o recta).
# Se agregan AIC() y BIC() de R (todos por ML exacta) solo como referencia.
criterios <- function(modelos, pmax = max(vapply(modelos, function(m) m$p, numeric(1)))) {
  nw <- unique(vapply(modelos, function(m) length(m$res_w), numeric(1)))
  stopifnot(length(nw) == 1)
  stopifnot(length(unique(vapply(modelos, function(m) m$d, numeric(1)))) == 1,
            length(unique(vapply(modelos, function(m) m$tendencia, logical(1)))) == 1,
            length(unique(vapply(modelos, function(m) m$constante, logical(1)))) == 1)
  filas <- lapply(modelos, function(m) {
    r <- m$res_w[(pmax + 1):nw]; N <- length(r)
    s2 <- sum(r^2) / N
    data.frame(modelo = m$nombre, M = m$M, N = N, S_estrella = sum(r^2), sigma2_a = s2,
               AIC_curso = N * log(s2) + 2 * m$M, SBC_curso = N * log(s2) + m$M * log(N),
               AIC_R = AIC(m$modelo), BIC_R = BIC(m$modelo), stringsAsFactors = FALSE)
  })
  do.call(rbind, filas)
}

# ---- CSS propio con optim() ----------------------------------------------------
# Residuos condicionales: e_t = 0 para t <= p y, para t > p,
#   e_t = x_t - sum phi_i x_{t-i} - sum theta_i e_{t-i}   (theta con signo de arima)
# con x_t = y_t - mu_t, mu_t = b0 + b1 t si hay recta. Se minimiza S = sum e_t^2.
css_residuos <- function(par, y, p, q, tendencia = FALSE) {
  n <- length(y)
  phi <- if (p > 0) par[1:p] else numeric(0)
  th <- if (q > 0) par[p + (1:q)] else numeric(0)
  mu <- if (tendencia) par[p + q + 1] + par[p + q + 2] * seq_len(n) else rep(0, n)
  x <- y - mu; e <- numeric(n)
  for (t in (p + 1):n) {
    ar <- if (p > 0) sum(phi * x[t - (1:p)]) else 0
    ma <- 0
    if (q > 0) for (i in 1:q) if (t - i >= 1) ma <- ma + th[i] * e[t - i]
    e[t] <- x[t] - ar - ma
  }
  e
}

# y: serie ya transformada y, si hace falta, diferenciada (estacionaria)
css_propio <- function(y, p, q, tendencia = FALSE) {
  n <- length(y)
  ini <- rep(0, p + q)
  esc <- rep(0.1, p + q)
  if (tendencia) {
    b <- coef(lm(y ~ seq_len(n)))
    ini <- c(ini, b); esc <- c(esc, abs(b) + 1e-3)
  }
  fn <- function(par) sum(css_residuos(par, y, p, q, tendencia)[(p + 1):n]^2)
  o <- optim(ini, fn, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000, parscale = esc))
  e <- css_residuos(o$par, y, p, q, tendencia)[(p + 1):n]
  list(par = o$par, S = o$value, sigma2 = sum(e^2) / length(e), convergencia = o$convergence)
}

# Verificacion (bono): contra arima(..., method = "CSS") sobre la misma serie
verificar_css <- function(y, p, q, tendencia = FALSE) {
  n <- length(y)
  a <- if (tendencia) arima(y, order = c(p, 0, q), xreg = cbind(t = seq_len(n)),
                            include.mean = TRUE, method = "CSS")
       else arima(y, order = c(p, 0, q), include.mean = FALSE, method = "CSS")
  o <- css_propio(y, p, q, tendencia)
  data.frame(coef = names(coef(a)), arima_CSS = unname(coef(a)), propio = o$par,
             dif_abs = abs(unname(coef(a)) - o$par),
             coincide = abs(unname(coef(a)) - o$par) < 5e-3)
}
