# 00-lectura.R -- lectura de las series, fichas y utilidades de formato/grafico.
# Ninguna funcion lee objetos globales.

leer_serie <- function(archivo) {
  dat <- read.csv(archivo, stringsAsFactors = FALSE)
  stopifnot(all(c("fecha", "valor") %in% names(dat)))
  dat$fecha <- as.Date(dat$fecha)
  stopifnot(!anyNA(dat$fecha), !anyNA(dat$valor), !anyDuplicated(dat$fecha))
  dat
}

# Ficha: nombre, unidad, frecuencia, fechas, T, minimo, maximo, media
ficha_serie <- function(dat, nombre, unidad, frecuencia) {
  data.frame(
    Nombre = nombre, Unidad = unidad, Frecuencia = frecuencia,
    Inicio = format(min(dat$fecha)), Fin = format(max(dat$fecha)),
    T = nrow(dat), Minimo = min(dat$valor), Maximo = max(dat$valor),
    Media = mean(dat$valor), stringsAsFactors = FALSE
  )
}

# Formato numerico con coma decimal
fmt <- function(x, d = 3) {
  ifelse(is.na(x), "NA",
         format(round(x, d), nsmall = d, decimal.mark = ",", trim = TRUE))
}

# Grafico de la serie en el tiempo (titulo, ejes con nombre y unidad, fechas legibles)
graficar_serie <- function(dat, titulo, unidad, archivo, paso_fechas = "6 months") {
  png(archivo, width = 1400, height = 800, res = 150)
  par(mar = c(5, 4.8, 3.2, 1))
  plot(dat$fecha, dat$valor, type = "l", lwd = 1.4, col = "#1f4e79", xaxt = "n",
       xlab = "Fecha (primer dia del periodo)", ylab = unidad, main = titulo)
  at <- seq(min(dat$fecha), max(dat$fecha), by = paso_fechas)
  axis.Date(1, at = at, format = "%Y-%m", las = 2, cex.axis = 0.8)
  grid(nx = NA, ny = NULL)
  invisible(dev.off())
}
