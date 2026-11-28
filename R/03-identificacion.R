# 03-identificacion.R -- ACF, PACF y EACF muestrales de W_t.

# ACF (con bandas de Bartlett, para "se corta despues del rezago q?") y PACF (con
# banda +-1.96/sqrt(n), para "se corta despues del rezago p?"). La banda punteada
# gris en la ACF es la de ruido blanco (+-1.96/sqrt(n)).
graficar_acf_pacf <- function(x, m, archivo, titulo = "") {
  n <- length(x)
  a <- acf(x, lag.max = m, plot = FALSE)$acf[-1]
  p <- pacf(x, lag.max = m, plot = FALSE)$acf[, 1, 1]
  bart <- 1.96 * sqrt((1 + 2 * c(0, cumsum(a^2)[-m])) / n)
  bp <- 1.96 / sqrt(n)
  png(archivo, width = 1500, height = 650, res = 150)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  lim <- 1.05 * max(abs(c(a, p, bart)))
  plot(1:m, a, type = "h", lwd = 2, ylim = c(-lim, lim), xlab = "Rezago",
       ylab = "ACF muestral", main = paste("ACF", titulo), cex.main = 0.95)
  abline(h = 0); abline(h = c(-1, 1) * bp, lty = 3, col = "grey50")
  lines(1:m, bart, lty = 2, col = "blue"); lines(1:m, -bart, lty = 2, col = "blue")
  plot(1:m, p, type = "h", lwd = 2, ylim = c(-lim, lim), xlab = "Rezago",
       ylab = "PACF muestral", main = paste("PACF", titulo), cex.main = 0.95)
  abline(h = 0); abline(h = c(-1, 1) * bp, lty = 2, col = "blue")
  invisible(dev.off())
}

# Funciones muestrales como tabla (para el informe)
tabla_acf_pacf <- function(x, m) {
  n <- length(x)
  a <- acf(x, lag.max = m, plot = FALSE)$acf[-1]
  p <- pacf(x, lag.max = m, plot = FALSE)$acf[, 1, 1]
  bart <- 1.96 * sqrt((1 + 2 * c(0, cumsum(a^2)[-m])) / n)
  data.frame(rezago = 1:m, ACF = a, banda_Bartlett = bart, PACF = p,
             banda_PACF = 1.96 / sqrt(n),
             sig_ACF = abs(a) > bart, sig_PACF = abs(p) > 1.96 / sqrt(n))
}

# ---- EACF por regresiones iteradas (Tsay y Tiao, 1984) -------------------------
# Para cada k (orden AR) y j (orden MA): se estiman los coeficientes AR de un
# ARMA(k, j) con j regresiones MCO iteradas de z_t sobre z_{t-1..t-k} y los residuos
# de la iteracion previa rezagados 1..j; con ellos se filtra la parte AR,
# w_t = z_t - phi1 z_{t-1} - ... - phik z_{t-k}, y la entrada (k, j) es la ACF
# muestral de w en el rezago j + 1. Simbolo "x" si |r| > 2 / sqrt(n - k - j).
eacf_propia <- function(z, ar.max = 7, ma.max = 13) {
  z <- z - mean(z); n <- length(z)
  rez <- function(x, h) c(rep(NA_real_, h), x[seq_len(length(x) - h)])
  M <- matrix(NA_real_, ar.max + 1, ma.max + 1,
              dimnames = list(paste0("AR", 0:ar.max), paste0("MA", 0:ma.max)))
  S <- matrix("", ar.max + 1, ma.max + 1, dimnames = dimnames(M))
  for (k in 0:ar.max) {
    Lz <- if (k > 0) do.call(cbind, lapply(1:k, function(i) rez(z, i))) else NULL
    e_prev <- NULL
    for (j in 0:ma.max) {
      if (j == 0) {
        if (k == 0) { phi <- numeric(0); e_cur <- z }
        else {
          ok <- stats::complete.cases(Lz)
          phi <- as.numeric(lm.fit(Lz[ok, , drop = FALSE], z[ok])$coefficients)
          e_cur <- z - drop(Lz %*% phi)
        }
      } else {
        Lm <- do.call(cbind, lapply(1:j, function(i) rez(e_prev, i)))
        Xd <- cbind(Lz, Lm)
        ok <- stats::complete.cases(Xd)
        cf <- as.numeric(lm.fit(Xd[ok, , drop = FALSE], z[ok])$coefficients)
        phi <- if (k > 0) cf[1:k] else numeric(0)
        e_cur <- rep(NA_real_, n); e_cur[ok] <- z[ok] - drop(Xd[ok, , drop = FALSE] %*% cf)
      }
      filt <- if (k > 0) z - drop(Lz %*% phi) else z
      x <- filt[!is.na(filt)]
      r <- acf(x, lag.max = j + 1, plot = FALSE)$acf[j + 2]
      M[k + 1, j + 1] <- r
      S[k + 1, j + 1] <- if (abs(r) > 2 / sqrt(n - k - j)) "x" else "o"
      e_prev <- e_cur
    }
  }
  list(eacf = M, simbolos = S, n = n)
}

# Verificacion (bono): contraste con TSA::eacf
verificar_eacf <- function(z, ar.max = 7, ma.max = 13) {
  propia <- eacf_propia(z, ar.max, ma.max)
  tsa <- NULL
  invisible(utils::capture.output(tsa <- TSA::eacf(z, ar.max = ar.max, ma.max = ma.max)))
  ref <- tsa$eacf
  ref <- ref[seq_len(nrow(propia$eacf)), seq_len(ncol(propia$eacf)), drop = FALSE]
  list(max_dif = max(abs(propia$eacf - ref), na.rm = TRUE),
       simbolos_iguales = mean(propia$simbolos == tsa$symbol[seq_len(nrow(ref)), seq_len(ncol(ref))]),
       propia = propia, tsa = tsa)
}
