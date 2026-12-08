# definir la exportacion uniforme de tablas cientificas

exportar_tabla_jpg <- function(datos, destino, titulo, nota = NULL, ancho = 12, alto = NULL) {

  if (nrow(datos) == 0) return(invisible(NULL))

  datos <- as.data.frame(datos)
  stopifnot(nrow(datos) <= 50)

  # formatear los valores para la presentacion
  datos[] <- lapply(datos, function(x) {
    if (is.numeric(x)) return(vapply(x, function(v) {
      if (is.na(v)) return("NA")
      if (!is.finite(v)) return(as.character(v))
      if (v == trunc(v)) return(format(v, scientific = FALSE, trim = TRUE))
      format(signif(v, 4), trim = TRUE)
    }, character(1)))
    if (is.logical(x)) return(ifelse(is.na(x), "NA", ifelse(x, "Yes", "No")))
    as.character(x)
  })

  datos[] <- lapply(datos, function(x) stringr::str_wrap(x, width = 40))

  # formatear los nombres de las columnas
  names(datos) <- stringr::str_to_sentence(gsub("_", " ", names(datos), fixed = TRUE))
  names(datos) <- stringr::str_replace_all(names(datos), c("(?i)\\bfdr\\b" = "FDR", "(?i)\\bcpg\\b" = "CpG", "(?i)\\brna\\b" = "RNA", "(?i)\\bdna\\b" = "DNA", "(?i)\\bbal\\b" = "BAL", "(?i)\\bpca\\b" = "PCA", "(?i)\\bpvalue\\b" = "P-value", "(?i)\\bci\\b" = "CI", "(?i)\\bnes\\b" = "NES", "(?i)\\bdeg\\b" = "DEG", "(?i)\\bensembl\\b" = "Ensembl"))

  # definir el estilo comun de las tablas
  tema <- gridExtra::ttheme_minimal(
    base_size = 11,
    base_family = "sans",
    core = list(
      fg_params = list(col = "#243447"),
      bg_params = list(fill = rep(c("white", "#EDF3F8"), length.out = nrow(datos)), col = "white"),
      padding = grid::unit(c(3, 4), "mm")
    ),
    colhead = list(
      fg_params = list(col = "white", fontface = "bold"),
      bg_params = list(fill = "#315C96", col = "white"),
      padding = grid::unit(c(3, 4), "mm")
    )
  )

  # calcular las dimensiones en un dispositivo grafico
  temporal <- tempfile(fileext = ".jpg")

  grDevices::jpeg(temporal, width = 12, height = 8, units = "in", res = 300)
  dispositivo <- grDevices::dev.cur()

  on.exit({
    if (dispositivo %in% grDevices::dev.list()) grDevices::dev.off(dispositivo)
    unlink(temporal)
  }, add = TRUE)

  tabla <- gridExtra::tableGrob(datos, rows = NULL, theme = tema)

  encabezado <- grid::textGrob(paste(strwrap(titulo, width = 95), collapse = "\n"), x = 0.5, hjust = 0.5, gp = grid::gpar(fontsize = 15, fontface = "bold", col = "#243447", fontfamily = "sans"))

  tiene_nota <- !is.null(nota) && nzchar(nota)

  pie <- if (tiene_nota) grid::textGrob(paste(strwrap(nota, width = 110), collapse = "\n"), x = 0.5, hjust = 0.5, gp = grid::gpar(fontsize = 10, col = "#536575", fontfamily = "sans")) else grid::nullGrob()

  # medir las dimensiones reales
  ancho_tabla <- grid::convertWidth(sum(tabla$widths), "in", valueOnly = TRUE)
  alto_tabla <- grid::convertHeight(sum(tabla$heights), "in", valueOnly = TRUE)

  ancho_titulo <- grid::convertWidth(grid::grobWidth(encabezado), "in", valueOnly = TRUE)
  alto_titulo <- grid::convertHeight(grid::grobHeight(encabezado), "in", valueOnly = TRUE) + 0.06

  ancho_nota <- if (tiene_nota) grid::convertWidth(grid::grobWidth(pie), "in", valueOnly = TRUE) else 0
  alto_nota <- if (tiene_nota) grid::convertHeight(grid::grobHeight(pie), "in", valueOnly = TRUE) + 0.06 else 0

  # fijar los margenes y las separaciones
  margen <- 0.25
  espacio <- 5 / 25.4

  ancho_final <- max(ancho_tabla, ancho_titulo, ancho_nota) + 2 * margen
  alto_final <- 2 * margen + alto_titulo + espacio + alto_tabla + (if (tiene_nota) espacio + alto_nota else 0)

  grDevices::dev.off(dispositivo)

  # exportar la imagen sin superposiciones
  dir.create(dirname(destino), recursive = TRUE, showWarnings = FALSE)

  grDevices::jpeg(destino, width = ancho_final, height = alto_final, units = "in", res = 300, quality = 100, bg = "white")
  dispositivo <- grDevices::dev.cur()

  grid::grid.newpage()

  posicion <- alto_final - margen

  # colocar el titulo
  grid::pushViewport(grid::viewport(x = 0.5, y = grid::unit(posicion - alto_titulo / 2, "in"), width = grid::unit(ancho_final, "in"), height = grid::unit(alto_titulo, "in")))
  grid::grid.draw(encabezado)
  grid::popViewport()

  posicion <- posicion - alto_titulo - espacio

  # colocar la tabla
  grid::pushViewport(grid::viewport(x = 0.5, y = grid::unit(posicion - alto_tabla / 2, "in"), width = grid::unit(ancho_tabla, "in"), height = grid::unit(alto_tabla, "in")))
  grid::grid.draw(tabla)
  grid::popViewport()

  # colocar la nota debajo de la tabla
  if (tiene_nota) {
    posicion <- posicion - alto_tabla - espacio
    grid::pushViewport(grid::viewport(x = 0.5, y = grid::unit(posicion - alto_nota / 2, "in"), width = grid::unit(ancho_final, "in"), height = grid::unit(alto_nota, "in")))
    grid::grid.draw(pie)
    grid::popViewport()
  }

  grDevices::dev.off(dispositivo)

  stopifnot(file.exists(destino), file.size(destino) > 0)

  invisible(destino)
}
