# ==============================================================================
# utils_tiempos.R  -  Registro de tiempo y memoria (base R, sin dependencias)
# ------------------------------------------------------------------------------
# Uso:  resultado <- medir("nombre_del_bloque", { ... código que DEVUELVE algo ... })
#
# Por qué esta versión: las anteriores devolvían NULL porque delegaban la
# ejecución en bench::mark (evaluación no-estándar) y el valor no volvía. Acá el
# bloque se evalúa DIRECTO con eval(substitute(expr), parent.frame()) —el idioma
# estándar de R, igual que system.time() pero devolviendo el valor—, de modo que
# SIEMPRE se devuelve el resultado real del bloque.
#
# Métricas:
#   tiempo_s : tiempo transcurrido (proc.time elapsed).
#   ram_MB   : pico de memoria del bloque (aprox.), como incremento del heap de R
#              (peak "max used" - "used" inicial), reproduciendo la conversión a
#              MB que usa el propio gc() (56 B por Ncell, 8 B por Vcell en 64 bits).
# Se agrega una fila a tiempos_<script_name>.csv.
# ==============================================================================

medir <- function(bloque, expr) {
  quoted <- substitute(expr)                 # captura la expresión SIN evaluar
  env    <- parent.frame()                   # entorno del llamador

  invisible(gc(reset = TRUE, full = TRUE))    # resetea el contador de "max used"
  base   <- gc(full = TRUE)
  a_mb   <- function(m) (m["Ncells", "used"] * 56 + m["Vcells", "used"] * 8) / 1024^2
  base_mb <- a_mb(base)

  t0    <- proc.time()[["elapsed"]]
  valor <- eval(quoted, envir = env)          # <- evaluación directa: devuelve el valor
  seg   <- proc.time()[["elapsed"]] - t0

  g       <- gc(full = TRUE)
  peak_mb <- (g["Ncells", "max used"] * 56 + g["Vcells", "max used"] * 8) / 1024^2
  ram     <- max(0, peak_mb - base_mb)

  # Registro en tiempos_<script_name>.csv
  scr  <- if (exists("script_name", envir = env)) get("script_name", envir = env) else "NA"
  fila <- data.frame(script = scr, bloque = bloque, fecha = as.character(Sys.time()),
                     tiempo_s = round(seg, 3), ram_MB = round(ram, 1),
                     stringsAsFactors = FALSE)
  archivo <- paste0("tiempos_", scr, ".csv")
  write.table(fila, archivo, sep = ",", row.names = FALSE,
              col.names = !file.exists(archivo), append = file.exists(archivo))
  message(sprintf("  [tiempo] %-24s %8.2fs  %10.1f MB", bloque, seg, ram))

  valor                                       # devuelve SIEMPRE el resultado del bloque
}
