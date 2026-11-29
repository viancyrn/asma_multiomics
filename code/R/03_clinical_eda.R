# Clinical exploratory data analysis
# Dataset: GSE201872 / GSE210843
# Cohorte seleccionada: 15 Asthma + 16 Control

# 1. preparar el entorno y la cohorte
library(tidyverse)

setwd("/Volumes/BACKUPS/asma_multiomics")

tabdir <- "results/tables"
figdir <- "results/figures"
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

colores <- c(Control = "#C76C59", Asthma = "#315C96")
guardar_tabla <- function(x, nombre) readr::write_csv(x, file.path(tabdir, nombre))
guardar_figura <- function(p, nombre, ancho = 11, alto = 8) {
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".png")), p, width = ancho, height = alto, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".pdf")), p, width = ancho, height = alto, bg = "white")
}

# cargar el manifiesto utilizado en los analisis de rnaseq
manifest <- read.csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", stringsAsFactors = FALSE)

# cargar los datos clinicos seleccionados en el analisis previo
ruta_clinica <- "data/metadata/selected_samples_n31.rds"
stopifnot(file.exists(ruta_clinica))
selected_samples <- readRDS(ruta_clinica)

variables_clinicas <- c(
  "feno", "ige", "blood_eo_abs", "bal_eo", "bal_neut",
  "fev1_pct", "fev1_abs", "fvc_abs", "step",
  "ancestry_pc1", "ancestry_pc2", "ancestry_pc3"
)

stopifnot(
  nrow(manifest) == 31,
  !anyDuplicated(manifest$geo_id),
  !anyDuplicated(selected_samples$geo_id),
  all(manifest$geo_id %in% selected_samples$geo_id),
  all(variables_clinicas %in% names(selected_samples)),
  sum(manifest$rnaseq_group == "Asthma") == 15,
  sum(manifest$rnaseq_group == "Control") == 16
)

# integrar la metadata clinica con el manifiesto
clinical_eda <- manifest |>
  dplyr::left_join(
    selected_samples |>
      dplyr::select(geo_id, dplyr::all_of(variables_clinicas)),
    by = "geo_id"
  ) |>
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(c("age", "bmi", "feno", "ige", "blood_eo_abs",
                      "bal_eo", "bal_neut", "fev1_pct", "fev1_abs",
                      "fvc_abs", "ancestry_pc1", "ancestry_pc2", "ancestry_pc3")),
      as.numeric
    ),
    rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")),
    fev1_fvc = dplyr::if_else(
      !is.na(fvc_abs) & fvc_abs > 0,
      fev1_abs / fvc_abs,
      NA_real_
    )
  )

stopifnot(nrow(clinical_eda) == 31, !anyDuplicated(clinical_eda$geo_id))
print(table(clinical_eda$rnaseq_group))

# 2. evaluar disponibilidad y caracteristicas clinicas
variables_numericas <- c(
  "age", "bmi", "feno", "ige", "blood_eo_abs",
  "bal_eo", "bal_neut", "fev1_pct", "fev1_abs",
  "fvc_abs", "fev1_fvc"
)

# resumir valores faltantes por grupo
missing_data <- clinical_eda |>
  dplyr::select(rnaseq_group, dplyr::all_of(variables_numericas), step) |>
  dplyr::group_by(rnaseq_group) |>
  dplyr::summarise(
    n_participants = dplyr::n(),
    dplyr::across(dplyr::all_of(c(variables_numericas, "step")), ~ sum(is.na(.x))),
    .groups = "drop"
  ) |>
  tidyr::pivot_longer(
    cols = -c(rnaseq_group, n_participants),
    names_to = "variable",
    values_to = "n_missing"
  ) |>
  dplyr::mutate(
    n_available = n_participants - n_missing,
    pct_missing = 100 * n_missing / n_participants
  )

# calcular medianas y rangos intercuartilicos
clinical_eda <- clinical_eda |> dplyr::mutate(fev1_pct = fev1_pct * 100)
clinical_summary <- clinical_eda |>
  dplyr::select(rnaseq_group, dplyr::all_of(variables_numericas)) |>
  tidyr::pivot_longer(-rnaseq_group, names_to = "variable", values_to = "value") |>
  dplyr::group_by(rnaseq_group, variable) |>
  dplyr::summarise(
    n = sum(!is.na(value)),
    median = if (n > 0) median(value, na.rm = TRUE) else NA_real_,
    q1 = if (n > 0) unname(quantile(value, 0.25, na.rm = TRUE)) else NA_real_,
    q3 = if (n > 0) unname(quantile(value, 0.75, na.rm = TRUE)) else NA_real_,
    .groups = "drop"
  )

print(clinical_summary, n = Inf)
print(missing_data, n = Inf)

guardar_tabla(clinical_summary, "08_clinical_descriptive_statistics_n31.csv")
guardar_tabla(missing_data, "09_clinical_missing_data_n31.csv")

# 3. comparar biomarcadores y funcion pulmonar
biomarcadores <- c(
  "feno", "ige", "blood_eo_abs", "bal_eo", "bal_neut",
  "fev1_pct", "fev1_abs", "fvc_abs", "fev1_fvc"
)

# convertir fracciones a porcentajes solamente cuando corresponda
a_porcentaje <- function(x) {
  valores <- x[is.finite(x)]
  if (length(valores) > 0 && all(valores >= 0 & valores <= 1)) x * 100 else x
}

clinical_long <- clinical_eda |>
  dplyr::select(rnaseq_group, dplyr::all_of(biomarcadores)) |>
  dplyr::mutate(
    bal_eo = a_porcentaje(bal_eo),
    bal_neut = a_porcentaje(bal_neut),
    fev1_pct = fev1_pct * 100
  ) |>
  tidyr::pivot_longer(-rnaseq_group, names_to = "biomarker", values_to = "value") |>
  dplyr::mutate(
    biomarker = factor(
      biomarker,
      levels = biomarcadores,
      labels = c(
        "FeNO (ppb)", "Total IgE", "Blood eosinophils",
        "BAL eosinophils (%)", "BAL neutrophils (%)",
        "FEV1 (% predicted)", "FEV1 (L)", "FVC (L)", "FEV1/FVC"
      )
    )
  )

# calcular pruebas mann-whitney con correccion bh
clinical_stats <- clinical_long |>
  dplyr::group_by(biomarker) |>
  dplyr::group_modify(~ {
    datos <- .x |> dplyr::filter(is.finite(value))
    control <- datos$value[datos$rnaseq_group == "Control"]
    asthma <- datos$value[datos$rnaseq_group == "Asthma"]
    
    tibble(
      n_control = length(control),
      n_asthma = length(asthma),
      p_value = if (length(control) >= 2 && length(asthma) >= 2)
        stats::wilcox.test(control, asthma, exact = FALSE)$p.value
      else NA_real_
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    p_adjusted = p.adjust(p_value, method = "BH"),
    p_label = if_else(
      is.na(p_adjusted),
      "FDR = NA",
      paste0("FDR = ", format.pval(p_adjusted, digits = 2, eps = 0.001))
    )
  )

print(clinical_stats, n = Inf)
guardar_tabla(clinical_stats |> dplyr::select(-p_label), "10_clinical_biomarker_statistics_n31.csv")

# visualizar distribuciones individuales y diferencias entre grupos
fig_clinical <- ggplot(clinical_long, aes(rnaseq_group, value, fill = rnaseq_group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.45) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.8) +
  geom_text(
    data = clinical_stats,
    aes(x = 1.5, y = Inf, label = p_label),
    inherit.aes = FALSE,
    vjust = 1.5,
    size = 3.2
  ) +
  facet_wrap(~biomarker, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = colores) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.22))) +
  labs(
    title = "Clinical characteristics of the asthma cohort",
    subtitle = "Asthma (n = 15) versus Control (n = 16)",
    x = "Clinical group",
    y = NULL,
    caption = "Boxes show median and interquartile range; points represent participants. Two-sided Mann-Whitney tests with BH adjustment across nine comparisons. Sample sizes vary according to data availability."
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0)
  )

print(fig_clinical)
guardar_figura(fig_clinical, "08_clinical_distributions_n31", 12, 9)

# 4. explorar inflamacion y funcion pulmonar en asma
# evaluar asociaciones entre biomarcadores inflamatorios y fev1/fvc
inflammacion <- clinical_eda |>
  dplyr::filter(rnaseq_group == "Asthma") |>
  dplyr::transmute(
    geo_id,
    feno,
    bal_eo = a_porcentaje(bal_eo),
    fev1_fvc
  )

correlation_data <- dplyr::bind_rows(
  inflammacion |> dplyr::transmute(geo_id, biomarker = "FeNO (ppb)", value = feno, fev1_fvc),
  inflammacion |> dplyr::transmute(geo_id, biomarker = "BAL eosinophils (%)", value = bal_eo, fev1_fvc)
) |>
  dplyr::filter(is.finite(value), is.finite(fev1_fvc))

# calcular correlaciones de spearman con correccion bh
correlation_summary <- correlation_data |>
  dplyr::group_by(biomarker) |>
  dplyr::group_modify(~ {
    datos <- .x
    n_pairs <- nrow(datos)
    
    if (n_pairs < 3 || n_distinct(datos$value) < 2 || n_distinct(datos$fev1_fvc) < 2) {
      return(tibble(n_pairs = n_pairs, spearman_rho = NA_real_, p_value = NA_real_))
    }
    
    prueba <- cor.test(datos$value, datos$fev1_fvc, method = "spearman", exact = FALSE)
    
    tibble(
      n_pairs = n_pairs,
      spearman_rho = unname(prueba$estimate),
      p_value = prueba$p.value
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    p_adjusted = p.adjust(p_value, method = "BH")
  )

print(correlation_summary, n = Inf)
guardar_tabla(correlation_summary, "11_clinical_inflammation_correlations_n31.csv")

# visualizar las correlaciones exploratorias
fig_correlations <- ggplot(correlation_data, aes(value, fev1_fvc)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "grey60") +
  geom_point(color = "#315C96", size = 2.6, alpha = 0.85) +
  facet_wrap(~biomarker, scales = "free_x", ncol = 2) +
  labs(
    title = "Airway inflammation and lung function in asthma",
    subtitle = "Exploratory associations in participants with asthma",
    x = "Inflammatory biomarker",
    y = "FEV1/FVC ratio",
    caption = "Spearman correlations were calculated using complete observations; BH adjustment was applied across two comparisons. Dashed linear trends are shown for visualization only."
  ) +
  theme_classic(base_size = 12) +
  theme(strip.text = element_text(face = "bold"))

print(fig_correlations)
guardar_figura(fig_correlations, "09_inflammation_lung_function_n31", 10, 5.5)

# 5. documentar la cohorte y la reproducibilidad
# resumir sexo y cohorte de reclutamiento
resumen_cohorte <- clinical_eda |>
  dplyr::count(rnaseq_group, recruitment_source, sex, name = "n")

print(tibble::as_tibble(resumen_cohorte), n = Inf)
guardar_tabla(resumen_cohorte, "12_clinical_cohort_composition_n31.csv")

# registrar las variables y metodos utilizados
metodos <- c(
  "Cohort: 31 matched participants (15 Asthma, 16 Control)",
  "Clinical dataset: GSE201872 / GSE210843",
  "Clinical comparisons: two-sided Mann-Whitney U tests",
  "Multiple testing: Benjamini-Hochberg correction across nine biomarkers",
  "Correlation analysis: Spearman, asthma participants only",
  "Correlation adjustment: Benjamini-Hochberg across two comparisons",
  "Lung function: FEV1/FVC derived from absolute FEV1 and FVC measurements",
  "Analyses are exploratory and based on available clinical observations"
)

writeLines(metodos, file.path(tabdir, "13_clinical_eda_methods.txt"))