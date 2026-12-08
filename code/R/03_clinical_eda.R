# Clinical exploratory data analysis
# Dataset: GSE201872 / GSE210843
# Cohorte seleccionada: 15 Asthma + 16 Control

# 1. preparar el entorno y la cohorte
library(tidyverse)
library(gridExtra)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

tabdir <- "results/clinical_eda/tables"
figdir <- "results/clinical_eda/figures"
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

colores <- c(Control = "#C76C59", Asthma = "#315C96")

formato_p <- function(x) vapply(x, function(p) if (is.na(p)) "—" else format.pval(p, digits = 3, eps = 0.001), character(1))
formato_mediana <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return("NA"); q <- quantile(x, c(.25, .5, .75)); sprintf("%.2f [%.2f–%.2f]", q[2], q[1], q[3]) }
formato_media <- function(x) { x <- x[is.finite(x)]; if (length(x) < 2) return("NA"); sprintf("%.1f ± %.1f", mean(x), sd(x)) }
formato_n <- function(x, nivel) sprintf("%d (%.1f%%)", sum(as.character(x) == nivel, na.rm = TRUE), 100 * mean(as.character(x) == nivel, na.rm = TRUE))

# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, ancho = 12, alto = NULL, titulo = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}

# conservar las tablas clinicas en csv y jpg
guardar_tabla <- function(datos, nombre, titulo, nota = NULL) {
  readr::write_csv(datos, file.path(tabdir, paste0(nombre, ".csv")))
  guardar_tabla_jpg(datos, nombre, ancho = 14, titulo = titulo, nota = nota)
}

# guardar las figuras en formato png
# definir el estilo comun de las figuras
tema_figuras <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 15, face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 6)),
  plot.subtitle = ggplot2::element_text(size = 12, hjust = 0.5, margin = ggplot2::margin(b = 10)),
  plot.caption = ggplot2::element_text(size = 10, hjust = 0.5, colour = "#536575", margin = ggplot2::margin(t = 10)),
  plot.title.position = "plot",
  plot.caption.position = "plot",
  plot.margin = ggplot2::margin(12, 12, 12, 12)
)

guardar_figura <- function(p, nombre, ancho = 11, alto = 7) {
  destino <- file.path(figdir, paste0(nombre, ".png"))
  ggplot2::ggsave(destino, plot = if (inherits(p, "ggplot")) p + tema_figuras else p, width = ancho, height = alto, dpi = 300, bg = "white")
  stopifnot(file.exists(destino), file.size(destino) > 0)
}

# 2. cargar metadatos y definir las cohortes
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", show_col_types = FALSE)
selected_samples <- readRDS("data/metadata/selected_samples_n31.rds")
variables_clinicas <- c("feno", "ige", "blood_eo_abs", "bal_eo", "bal_neut", "fev1_pct", "fev1_abs", "fvc_abs", "step", "ancestry_pc1", "ancestry_pc2", "ancestry_pc3")
stopifnot(nrow(manifest) == 31, !anyDuplicated(manifest$geo_id), !anyDuplicated(selected_samples$geo_id), all(manifest$geo_id %in% selected_samples$geo_id), all(variables_clinicas %in% names(selected_samples)))
clinical_eda <- manifest |>
  dplyr::left_join(dplyr::select(selected_samples, geo_id, dplyr::all_of(variables_clinicas)), by = "geo_id") |>
  dplyr::mutate(
    dplyr::across(dplyr::all_of(c("age", "bmi", "feno", "ige", "blood_eo_abs", "bal_eo", "bal_neut", "fev1_pct", "fev1_abs", "fvc_abs")), as.numeric),
    rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")),
    fev1_fvc = dplyr::if_else(is.finite(fvc_abs) & fvc_abs > 0, fev1_abs / fvc_abs, NA_real_),
    fev1_pct = fev1_pct * 100,
    bal_eos_pct = bal_eo * 100,
    bal_neut_pct = bal_neut * 100,
    age_group = cut(age, breaks = c(18, 30, 40, 50, Inf), labels = c("18–29", "30–39", "40–49", "≥50"), right = FALSE, include.lowest = TRUE)
  )
cohortes <- list(n31 = clinical_eda)

# 3. definir variables y pruebas estadisticas
variables_numericas <- c(
  age = "Age, years", bmi = "BMI, kg/m²", feno = "FeNO, ppb", ige = "Total IgE",
  blood_eo_abs = "Blood eosinophils", bal_eos_pct = "BAL eosinophils, %",
  bal_neut_pct = "BAL neutrophils, %", fev1_pct = "FEV1, % predicted",
  fev1_abs = "FEV1, L", fvc_abs = "FVC, L", fev1_fvc = "FEV1/FVC ratio"
)
prueba_fisher <- function(datos, variable, simular = FALSE) {
  t <- table(datos$rnaseq_group, datos[[variable]])
  if (ncol(t) < 2 || any(rowSums(t) == 0)) return(NA_real_)
  if (simular) { set.seed(123); return(fisher.test(t, simulate.p.value = TRUE, B = 10000)$p.value) }
  fisher.test(t)$p.value
}
prueba_wilcox <- function(datos, variable) {
  x <- datos[[variable]][datos$rnaseq_group == "Control"]
  y <- datos[[variable]][datos$rnaseq_group == "Asthma"]
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  wilcox.test(x, y, exact = FALSE)$p.value
}
fila_continua <- function(datos, variable, etiqueta) {
  tibble(Characteristic = etiqueta,
         Asthma = formato_mediana(datos[[variable]][datos$rnaseq_group == "Asthma"]),
         Control = formato_mediana(datos[[variable]][datos$rnaseq_group == "Control"]),
         `p-value` = prueba_wilcox(datos, variable))
}
filas_categoricas <- function(datos, variable, titulo, niveles, simular = FALSE) {
  p <- prueba_fisher(datos, variable, simular)
  base <- tibble(Characteristic = titulo, Asthma = "", Control = "", `p-value` = p)
  detalle <- purrr::map_dfr(niveles, function(nivel) tibble(
    Characteristic = paste0("  ", nivel),
    Asthma = formato_n(datos[[variable]][datos$rnaseq_group == "Asthma"], nivel),
    Control = formato_n(datos[[variable]][datos$rnaseq_group == "Control"], nivel),
    `p-value` = NA_real_
  ))
  dplyr::bind_rows(base, detalle)
}

# 4. crear tablas demograficas con pruebas de edad y sexo
crear_demografia <- function(datos) {
  n_a <- sum(datos$rnaseq_group == "Asthma"); n_c <- sum(datos$rnaseq_group == "Control")
  tabla <- dplyr::bind_rows(
    tibble(Characteristic = "Participants, n", Asthma = as.character(n_a), Control = as.character(n_c), `p-value` = NA_real_),
    filas_categoricas(datos, "sex", "Sex", c("Female", "Male")),
    tibble(Characteristic = "Age, years (mean ± SD)", Asthma = formato_media(datos$age[datos$rnaseq_group == "Asthma"]), Control = formato_media(datos$age[datos$rnaseq_group == "Control"]), `p-value` = NA_real_),
    fila_continua(datos, "age", "Age, years (median [Q1–Q3])"),
    filas_categoricas(datos, "age_group", "Age distribution", c("18–29", "30–39", "40–49", "≥50"), simular = TRUE),
    filas_categoricas(datos, "recruitment_source", "Recruitment cohort", c("ABRIDGE", "CABFIR"))
  )
  dplyr::mutate(tabla, `p-value` = formato_p(`p-value`))
}

# 5. crear tabla clinica con estadisticas por grupo
crear_tabla_clinica <- function(datos) {
  n_a <- sum(datos$rnaseq_group == "Asthma"); n_c <- sum(datos$rnaseq_group == "Control")
  tabla <- dplyr::bind_rows(
    tibble(Characteristic = "Participants, n", Asthma = as.character(n_a), Control = as.character(n_c), `p-value` = NA_real_),
    filas_categoricas(datos, "sex", "Sex", c("Female", "Male")),
    filas_categoricas(datos, "recruitment_source", "Recruitment cohort", c("ABRIDGE", "CABFIR")),
    purrr::imap_dfr(variables_numericas, function(etiqueta, variable) fila_continua(datos, variable, etiqueta))
  )
  dplyr::mutate(tabla, `p-value` = formato_p(`p-value`))
}

# 6. calcular estadisticas detalladas y datos faltantes
crear_resumen <- function(datos) {
  purrr::imap_dfr(variables_numericas, function(etiqueta, variable) {
    tibble::tibble(
      Characteristic = etiqueta,
      Asthma = formato_mediana(datos[[variable]][datos$rnaseq_group == "Asthma"]),
      Control = formato_mediana(datos[[variable]][datos$rnaseq_group == "Control"])
    )
  })
}

crear_missing <- function(datos) {
  variables <- c(variables_numericas, step = "Asthma treatment step")
  n_a <- sum(datos$rnaseq_group == "Asthma")
  n_c <- sum(datos$rnaseq_group == "Control")
  
  purrr::imap_dfr(variables, function(etiqueta, variable) {
    x_a <- datos[[variable]][datos$rnaseq_group == "Asthma"]
    x_c <- datos[[variable]][datos$rnaseq_group == "Control"]
    n_disponibles_a <- sum(!is.na(x_a))
    n_disponibles_c <- sum(!is.na(x_c))
    n_disponibles <- n_disponibles_a + n_disponibles_c
    
    tibble::tibble(
      Characteristic = etiqueta,
      Asthma = sprintf("%d/%d", n_disponibles_a, n_a),
      Control = sprintf("%d/%d", n_disponibles_c, n_c),
      Missing = n_a + n_c - n_disponibles,
      Completeness = sprintf("%.1f%%", 100 * n_disponibles / (n_a + n_c))
    )
  })
}

# 7. generar y guardar todas las tablas para n31
for (nombre in names(cohortes)) {
  datos <- cohortes[[nombre]]
  n_a <- sum(datos$rnaseq_group == "Asthma"); n_c <- sum(datos$rnaseq_group == "Control")
  subtitulo <- paste0("Asthma (n = ", n_a, ") vs Control (n = ", n_c, ")")
  guardar_tabla(crear_demografia(datos), paste0("15_demographic_characteristics_", nombre), paste0("Table 1. Demographic characteristics (", nombre, ")"), subtitulo)
  guardar_tabla(crear_tabla_clinica(datos), paste0("14_clinical_characteristics_", nombre), paste0("Table 2. Clinical characteristics (", nombre, ")"), subtitulo)
  guardar_tabla(crear_stats(datos), paste0("10_clinical_biomarker_statistics_", nombre), paste0("Table 3. Clinical statistical comparisons (", nombre, ")"), "Mann–Whitney U test; BH-adjusted FDR")
  guardar_tabla(crear_resumen(datos), paste0("08_clinical_descriptive_statistics_", nombre), paste0("Table 4. Descriptive clinical statistics (", nombre, ")"), "Median and interquartile ranges")
  guardar_tabla(crear_missing(datos), paste0("09_clinical_missing_data_", nombre), paste0("Table 5. Clinical data completeness (", nombre, ")"), subtitulo)
  composicion <- datos |> dplyr::count(rnaseq_group, recruitment_source, sex, name = "n") |> dplyr::rename(Characteristic = recruitment_source)
  guardar_tabla(composicion, paste0("12_clinical_cohort_composition_", nombre), paste0("Table 6. Cohort composition (", nombre, ")"), subtitulo)
}

# 8. comparar biomarcadores y funcion pulmonar mediante figuras
variables_figura <- c("feno", "ige", "blood_eo_abs", "bal_eos_pct", "bal_neut_pct", "fev1_pct", "fev1_abs", "fvc_abs", "fev1_fvc")
etiquetas_figura <- c("FeNO (ppb)", "Total IgE", "Blood eosinophils", "BAL eosinophils (%)", "BAL neutrophils (%)", "FEV1 (% predicted)", "FEV1 (L)", "FVC (L)", "FEV1/FVC")
for (nombre in names(cohortes)) {
  datos <- cohortes[[nombre]]
  largo <- datos |>
    dplyr::select(rnaseq_group, dplyr::all_of(variables_figura)) |>
    tidyr::pivot_longer(-rnaseq_group, names_to = "biomarker", values_to = "value") |>
    dplyr::mutate(biomarker = factor(biomarker, levels = variables_figura, labels = etiquetas_figura))
  stats <- largo |>
    dplyr::group_by(biomarker) |>
    dplyr::group_modify(~{
      a <- .x$value[.x$rnaseq_group == "Asthma"]; c <- .x$value[.x$rnaseq_group == "Control"]
      tibble(p_value = wilcox.test(a, c, exact = FALSE)$p.value)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(FDR = p.adjust(p_value, method = "BH"), p_label = paste0("FDR = ", formato_p(FDR)))
  fig_clinical <- ggplot(largo, aes(rnaseq_group, value, fill = rnaseq_group)) +
    geom_boxplot(width = .5, outlier.shape = NA, alpha = .45) +
    geom_jitter(width = .12, size = 1.5, alpha = .8) +
    geom_text(data = stats, aes(x = 1.5, y = Inf, label = p_label), inherit.aes = FALSE, vjust = 1.5, size = 3.2) +
    facet_wrap(~biomarker, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = colores) +
    scale_y_continuous(expand = expansion(mult = c(.08, .22))) +
    labs(title = "Clinical characteristics of the asthma cohort", subtitle = paste0("Asthma (n = ", sum(datos$rnaseq_group == "Asthma"), ") vs Control (n = ", sum(datos$rnaseq_group == "Control"), ")"), x = "Clinical group", y = NULL, caption = "Mann–Whitney U tests with BH correction across nine comparisons.") +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", strip.text = element_text(face = "bold"))
  print(fig_clinical)
  guardar_figura(fig_clinical, paste0("08_clinical_distributions_", nombre), 12, 9)
}

# 9. explorar correlaciones entre inflamacion y funcion pulmonar
for (nombre in names(cohortes)) {
  datos <- cohortes[[nombre]] |> dplyr::filter(rnaseq_group == "Asthma")
  datos_cor <- dplyr::bind_rows(
    datos |> dplyr::transmute(biomarker = "FeNO (ppb)", value = feno, fev1_fvc),
    datos |> dplyr::transmute(biomarker = "BAL eosinophils (%)", value = bal_eos_pct, fev1_fvc)
  ) |> dplyr::filter(is.finite(value), is.finite(fev1_fvc))
  correlaciones <- datos_cor |>
    dplyr::group_by(biomarker) |>
    dplyr::group_modify(~{
      prueba <- cor.test(.x$value, .x$fev1_fvc, method = "spearman", exact = FALSE)
      tibble(n = nrow(.x), rho = unname(prueba$estimate), p_value = prueba$p.value)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(FDR = p.adjust(p_value, method = "BH")) |>
    dplyr::rename(Characteristic = biomarker)
  guardar_tabla(correlaciones, paste0("11_clinical_inflammation_correlations_", nombre), paste0("Table 7. Inflammation and lung function (", nombre, ")"), "Spearman correlation; participants with asthma")
  fig_cor <- ggplot(datos_cor, aes(value, fev1_fvc)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "grey60") +
    geom_point(color = "#315C96", size = 2.6, alpha = .85) +
    facet_wrap(~biomarker, scales = "free_x", ncol = 2) +
    labs(title = "Airway inflammation and lung function in asthma", subtitle = paste0("Exploratory associations (", nombre, ")"), x = "Inflammatory biomarker", y = "FEV1/FVC ratio", caption = "Spearman correlations with BH adjustment; linear trend shown for visualization only.") +
    theme_classic(base_size = 12)
  print(fig_cor)
  guardar_figura(fig_cor, paste0("09_inflammation_lung_function_", nombre), 10, 5.5)
}

# 10. documentar la reproducibilidad
metodos <- c(
  "Clinical dataset: GSE201872 / GSE210843",
  "Original cohort: n = 31 (15 Asthma, 16 Control)",
  "Continuous variables: median [Q1-Q3]; age also reported as mean +/- SD",
  "Categorical variables: n (%)",
  "Continuous comparisons: two-sided Mann-Whitney U tests",
  "Sex and recruitment cohort: Fisher exact test",
  "Age categories: Fisher exact test with Monte Carlo simulation (B = 10000, seed = 123)",
  "Clinical biomarker FDR: Benjamini-Hochberg correction",
  "Inflammation and lung function: Spearman correlation within asthma",
  "BAL eosinophil and neutrophil fractions converted to percentages",
  "FEV1 percent predicted converted to percentages once",
  "All tables exported as CSV and PNG"
)
writeLines(metodos, file.path(tabdir, "13_clinical_eda_methods.txt"))

# 11. comparar las caracteristicas demograficas y clinicas antes y despues del qc
# cargar los metadatos de ambas cohortes
manifest_n31 <- readr::read_csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", show_col_types = FALSE)
manifest_n29 <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE)
selected_samples <- readRDS("data/metadata/selected_samples_n31.rds")

tabdir <- "results/clinical_eda/tables"

# verificar la integridad de las cohortes
stopifnot(nrow(manifest_n31) == 31, nrow(manifest_n29) == 29, !anyDuplicated(manifest_n31$geo_id), !anyDuplicated(manifest_n29$geo_id), !anyDuplicated(selected_samples$geo_id), all(manifest_n29$geo_id %in% manifest_n31$geo_id), all(manifest_n31$geo_id %in% selected_samples$geo_id))

# definir las variables clinicas y sus etiquetas
variables_clinicas <- c("feno", "ige", "blood_eo_abs", "bal_eo", "bal_neut", "fev1_pct", "fev1_abs", "fvc_abs")
variables_numericas <- c(age = "Age, years", bmi = "BMI, kg/m²", feno = "FeNO, ppb", ige = "Total IgE", blood_eo_abs = "Blood eosinophils", bal_eos_pct = "BAL eosinophils, %", bal_neut_pct = "BAL neutrophils, %", fev1_pct = "FEV1, % predicted", fev1_abs = "FEV1, L", fvc_abs = "FVC, L", fev1_fvc = "FEV1/FVC ratio")

# preparar las variables clinicas con las mismas unidades
preparar_cohorte <- function(manifest) {manifest |> dplyr::select(-dplyr::any_of(c(variables_clinicas, "bal_eos_pct", "bal_neut_pct", "fev1_fvc"))) |>
    dplyr::left_join(selected_samples |> dplyr::select(geo_id, dplyr::all_of(variables_clinicas)), by = "geo_id", relationship = "one-to-one") |>
    dplyr::mutate(dplyr::across(dplyr::all_of(c("age", "bmi", variables_clinicas)), as.numeric), rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), bal_eos_pct = bal_eo * 100, bal_neut_pct = bal_neut * 100, fev1_pct = fev1_pct * 100, fev1_fvc = dplyr::if_else(is.finite(fvc_abs) & fvc_abs > 0, fev1_abs / fvc_abs, NA_real_))}

clinical_n31 <- preparar_cohorte(manifest_n31)
clinical_n29 <- preparar_cohorte(manifest_n29)

# verificar las dimensiones y la composicion clinica
stopifnot(nrow(clinical_n31) == 31, nrow(clinical_n29) == 29, sum(clinical_n31$rnaseq_group == "Asthma") == 15, sum(clinical_n31$rnaseq_group == "Control") == 16, sum(clinical_n29$rnaseq_group == "Asthma") == 14, sum(clinical_n29$rnaseq_group == "Control") == 15)

# definir el formato de los valores descriptivos
formato_mediana <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return("NA")
  q <- quantile(x, probs = c(0.25, 0.50, 0.75))
  sprintf("%.2f [%.2f–%.2f]", q[2], q[1], q[3])}

formato_p <- function(p) {if (is.na(p)) return("—")
  if (p < 0.001) return("< 0.001")
  sprintf("%.5f", p)}

formato_frecuencia <- function(x, nivel) {n <- sum(!is.na(x))
  if (n == 0) return("NA")
  frecuencia <- sum(x == nivel, na.rm = TRUE)
  sprintf("%d (%.1f%%)", frecuencia, 100 * frecuencia / n)}

# generar las filas para las variables categoricas
crear_filas_categoricas <- function(datos, variable, niveles) {control <- datos[[variable]][datos$rnaseq_group == "Control"]
  asthma <- datos[[variable]][datos$rnaseq_group == "Asthma"]
  
  tabla_fisher <- table(datos$rnaseq_group, datos[[variable]])
  p <- if (ncol(tabla_fisher) >= 2 && all(rowSums(tabla_fisher) > 0)) fisher.test(tabla_fisher)$p.value else NA_real_
  
  purrr::map_dfr(seq_along(niveles), function(i) {nivel <- niveles[i]
    tibble(Characteristic = paste0(variable, ": ", nivel), Control = formato_frecuencia(control, nivel), Asthma = formato_frecuencia(asthma, nivel), `p-value` = if (i == 1) formato_p(p) else "—", n_control = sum(!is.na(control)), n_asthma = sum(!is.na(asthma)))})}

# generar las filas para las variables continuas
crear_filas_continuas <- function(datos) {purrr::imap_dfr(variables_numericas, function(etiqueta, variable) {control <- datos[[variable]][datos$rnaseq_group == "Control"]
    asthma <- datos[[variable]][datos$rnaseq_group == "Asthma"]
    control <- control[is.finite(control)]
    asthma <- asthma[is.finite(asthma)]
    p <- if (length(control) >= 2 && length(asthma) >= 2) wilcox.test(control, asthma, exact = FALSE)$p.value else NA_real_
    tibble(Characteristic = etiqueta, Control = formato_mediana(control), Asthma = formato_mediana(asthma), `p-value` = formato_p(p), n_control = length(control), n_asthma = length(asthma))})}

# construir la tabla demografica y clinica completa
crear_table1 <- function(datos) {n_c <- sum(datos$rnaseq_group == "Control")
  n_a <- sum(datos$rnaseq_group == "Asthma")
  dplyr::bind_rows(tibble(Characteristic = "Participants, n", Control = as.character(n_c), Asthma = as.character(n_a), `p-value` = "—", n_control = n_c, n_asthma = n_a), crear_filas_categoricas(datos, "sex", c("Female", "Male")), crear_filas_categoricas(datos, "recruitment_source", c("ABRIDGE", "CABFIR")), crear_filas_continuas(datos))}

tabla_n31 <- crear_table1(clinical_n31)
tabla_n29 <- crear_table1(clinical_n29)

# verificar la concordancia con la tabla original de n31
tabla_original <- readr::read_csv(file.path(tabdir, "14_table1_demographic_clinical_characteristics_n31.csv"), show_col_types = FALSE)
stopifnot(nrow(tabla_n31) == 16, nrow(tabla_n29) == 16, identical(tabla_n31$Characteristic, tabla_original$Characteristic), identical(tabla_n31$Characteristic, tabla_n29$Characteristic))

# comparar los valores originales y reproducidos
verificacion_n31 <- tibble(Characteristic = tabla_original$Characteristic, same_control = tabla_original$Control == tabla_n31$Control, same_asthma = tabla_original$Asthma == tabla_n31$Asthma, same_pvalue = tabla_original$`p-value` == tabla_n31$`p-value`)
print(verificacion_n31, n = Inf, width = Inf)

# revisar cualquier diferencia antes de guardar los resultados
stopifnot(all(verificacion_n31$same_control), all(verificacion_n31$same_asthma), all(verificacion_n31$same_pvalue))

# combinar las dos cohortes en una sola tabla
tabla_comparacion <- tabla_n31 |>
  dplyr::select(Characteristic, `Control (n = 16)` = Control, `Asthma (n = 15)` = Asthma, `P-value (n = 31)` = `p-value`) |>
  dplyr::left_join(tabla_n29 |> dplyr::select(Characteristic, `Control (n = 15)` = Control, `Asthma (n = 14)` = Asthma, `P-value (n = 29)` = `p-value`), by = "Characteristic", relationship = "one-to-one")

# guardar las nuevas tablas sin modificar la tabla original
readr::write_csv(tabla_n29, file.path(tabdir, "14_table1_demographic_clinical_characteristics_n29.csv"))
readr::write_csv(tabla_comparacion, file.path(tabdir, "16_table1_cohort_comparison_n31_n29.csv"))

# revisar los resultados finales
print(tabla_n29, n = Inf, width = Inf)
print(tabla_comparacion, n = Inf, width = Inf)

# 12. exportar las tablas clinicas antes y despues del qc
source("code/R/utils/visualization.R")
figdir <- "results/clinical_eda/figures"
destino_presentacion <- path.expand("~/Desktop/RNAseq_results_review/1.2_clinical_characteristics")

# definir las notas metodologicas
nota_table1 <- "Continuous variables: median [Q1–Q3], Mann–Whitney U test. Categorical variables: n (%), Fisher's exact test. P-values are nominal and unadjusted."

# preparar las tablas para la presentacion
tabla_presentacion_n31 <- tabla_n31 |> dplyr::select(-n_control, -n_asthma) |> dplyr::rename(`Control (n = 16)` = Control, `Asthma (n = 15)` = Asthma)
tabla_presentacion_n29 <- tabla_n29 |> dplyr::select(-n_control, -n_asthma) |> dplyr::rename(`Control (n = 15)` = Control, `Asthma (n = 14)` = Asthma)

# exportar la cohorte original
exportar_tabla_jpg(tabla_presentacion_n31, file.path(figdir, "14_table1_demographic_clinical_characteristics_n31.jpg"), "Table 1. Demographic and clinical characteristics before RNA-seq QC (n = 31)", nota = nota_table1, ancho = 15)

# exportar la cohorte definitiva
exportar_tabla_jpg(tabla_presentacion_n29, file.path(figdir, "14_table1_demographic_clinical_characteristics_n29.jpg"), "Table 1. Demographic and clinical characteristics after RNA-seq QC (n = 29)", nota = nota_table1, ancho = 15)

# exportar la comparacion de las dos cohortes
exportar_tabla_jpg(tabla_comparacion, file.path(figdir, "16_table1_cohort_comparison_n31_n29.jpg"), "Demographic and clinical characteristics before and after RNA-seq QC", nota = paste(nota_table1, "P-values compare asthma and control participants within each cohort."), ancho = 19)

# copiar las tablas a la carpeta de presentacion
archivos_nuevos <- file.path(figdir, c("14_table1_demographic_clinical_characteristics_n31.jpg", "14_table1_demographic_clinical_characteristics_n29.jpg", "16_table1_cohort_comparison_n31_n29.jpg"))
dir.create(destino_presentacion, recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.exists(archivos_nuevos)), all(file.size(archivos_nuevos) > 0))
stopifnot(all(file.copy(archivos_nuevos, destino_presentacion, overwrite = TRUE)))

# verificar la integridad de los archivos copiados
stopifnot(identical(unname(tools::md5sum(archivos_nuevos)), unname(tools::md5sum(file.path(destino_presentacion, basename(archivos_nuevos))))))
file.info(file.path(destino_presentacion, basename(archivos_nuevos)))[, "size", drop = FALSE]