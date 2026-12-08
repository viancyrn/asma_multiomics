# 1. preparar el entorno y la cohorte final
library(tidyverse)
library(GEOquery)
library(limma)
library(matrixStats)
library(ggrepel)
library(gridExtra)
# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/dna_methylation/differential_methylation"
qcdir <- "results/dna_methylation/qc"
tabdir <- file.path(outdir, "tables")
figdir <- file.path(outdir, "figures")
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(600, getOption("timeout")))
colores <- c(Control = "#C76C59", Asthma = "#315C96")
colores_modelos <- c("Primary model" = "#315C96", "BAL-adjusted model" = "#67A58B", "Age/sex-adjusted model" = "#9870B0")
guardar_tabla <- function(datos, nombre) readr::write_csv(datos, file.path(tabdir, nombre))
# definir el estilo comun de las figuras
tema_figuras <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 15, face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 6)),
  plot.subtitle = ggplot2::element_text(size = 12, hjust = 0.5, margin = ggplot2::margin(b = 10)),
  plot.caption = ggplot2::element_text(size = 10, hjust = 0.5, colour = "#536575", margin = ggplot2::margin(t = 10)),
  plot.title.position = "plot",
  plot.caption.position = "plot",
  plot.margin = ggplot2::margin(12, 12, 12, 12)
)

guardar_figura <- function(p, nombre, ancho = 10, alto = 7) ggplot2::ggsave(file.path(figdir, paste0(nombre, ".png")), plot = if (inherits(p, "ggplot")) p + tema_figuras else p, width = ancho, height = alto, dpi = 300, bg = "white")
# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, ancho = 12, alto = NULL, titulo = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}
# definir los parametros de control de calidad
umbral_detection <- 0.01
max_fallo_muestra <- 0.05
max_fallo_sonda <- 0
umbral_fdr <- 0.05
umbral_fdr_exp <- 0.10
n_probes_pca <- 2000
n_probes_density <- 3000
# cargar la cohorte y las matrices filtradas
manifest <- readr::read_csv(file.path(qcdir, "tables", "01_methylation_sample_manifest_n29.csv"), show_col_types = FALSE) |> dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex), batch = factor(batch), age = as.numeric(age), bal_eos_pct = as.numeric(bal_eos_pct))
matriz_m <- readRDS(file.path(qcdir, "methylation_mvalues_filtered_n29.rds"))
matriz_beta <- readRDS(file.path(qcdir, "methylation_beta_values_filtered_n29.rds"))
stopifnot(nrow(manifest) == 29, identical(colnames(matriz_m), manifest$methylation_gsm), identical(dimnames(matriz_m), dimnames(matriz_beta)), all(is.finite(matriz_m)), all(matrixStats::rowVars(matriz_m) > 0))
pca_methyl <- readRDS(file.path(qcdir, "methylation_pca_filtered_n29.rds"))
n_pca <- nrow(pca_methyl$rotation)
# 2. evaluar el diseno estadistico
# definir los mismos modelos utilizados en rnaseq
formulas_modelos <- list(
  "Primary model" = ~ recruitment_source + rnaseq_group,
  "BAL-adjusted model" = ~ recruitment_source + bal_eos_pct + rnaseq_group,
  "Age/sex-adjusted model" = ~ recruitment_source + age + sex + rnaseq_group)
# evaluar un modelo adicional con el batch de metilacion
if (nlevels(manifest$batch) > 1) {
  formulas_modelos[["Batch-adjusted model"]] <- ~ recruitment_source + batch + rnaseq_group}
# verificar la estimabilidad y los grados de libertad
disenos <- purrr::map(formulas_modelos, function(formula) model.matrix(formula, data = manifest))
diagnostico_modelos <- purrr::imap_dfr(disenos, function(diseno, nombre) {
  tibble(
    model = nombre,
    n_samples = nrow(diseno),
    n_parameters = ncol(diseno),
    rank = qr(diseno)$rank,
    residual_df = nrow(diseno) - qr(diseno)$rank,
    condition_number = kappa(diseno, exact = TRUE),
    full_rank = qr(diseno)$rank == ncol(diseno),
    asthma_coefficient = "rnaseq_groupAsthma" %in% colnames(diseno))})
print(diagnostico_modelos, n = Inf, width = Inf)
guardar_tabla(diagnostico_modelos, "15_methylation_model_diagnostics_n29.csv")
modelos_principales <- diagnostico_modelos |>
  dplyr::filter(model %in% c("Primary model", "BAL-adjusted model", "Age/sex-adjusted model"))
stopifnot(all(modelos_principales$full_rank), all(modelos_principales$asthma_coefficient), all(modelos_principales$residual_df > 0), all(modelos_principales$n_samples == ncol(matriz_m)))
# conservar solamente los modelos estimables
modelos_validos <- diagnostico_modelos |>
  dplyr::filter(full_rank, asthma_coefficient, residual_df > 0, n_samples == ncol(matriz_m)) |>
  dplyr::pull(model)
disenos <- disenos[modelos_validos]
print(modelos_validos)
# documentar los modelos no estimables sin ajustar por variables colineales
modelos_no_validos <- diagnostico_modelos |>
  dplyr::filter(!model %in% modelos_validos)
print(modelos_no_validos)
guardar_tabla(modelos_no_validos, "16_non_estimable_methylation_models_n29.csv")
# 3. analizar la metilacion diferencial con limma
# utilizar exclusivamente la matriz final despues del filtrado
stopifnot(
  identical(matriz_m, readRDS(file.path(qcdir, "methylation_mvalues_filtered_n29.rds"))),
  identical(colnames(matriz_m), manifest$methylation_gsm),
  all(is.finite(matriz_m)),
  all(matrixStats::rowVars(matriz_m) > 0))
# calcular las diferencias descriptivas de beta-values
beta_asma <- rowMeans(matriz_beta[, manifest$rnaseq_group == "Asthma", drop = FALSE])
beta_control <- rowMeans(matriz_beta[, manifest$rnaseq_group == "Control", drop = FALSE])
diferencias_beta <- tibble(
  cpg_id = rownames(matriz_beta),
  mean_beta_asthma = unname(beta_asma),
  mean_beta_control = unname(beta_control),
  delta_beta = unname(beta_asma - beta_control))
# ajustar los modelos mediante empirical bayes
modelos_limma <- purrr::map(disenos, function(diseno) {
  stopifnot(nrow(diseno) == ncol(matriz_m), qr(diseno)$rank == ncol(diseno))
  modelo <- limma::lmFit(matriz_m, diseno)
  limma::eBayes(modelo, robust = TRUE, trend = FALSE)})
# extraer los contrastes asma frente a control
resultados_modelos <- purrr::imap(modelos_limma, function(modelo, nombre) {
  limma::topTable(modelo, coef = "rnaseq_groupAsthma", number = Inf, adjust.method = "BH", sort.by = "P", confint = TRUE) |>
    tibble::rownames_to_column("cpg_id") |>
    tibble::as_tibble() |>
    dplyr::rename(delta_m = logFC, mean_m = AveExpr, statistic = t, pvalue = P.Value, padj = adj.P.Val, ci_low = CI.L, ci_high = CI.R) |>
    dplyr::left_join(diferencias_beta, by = "cpg_id") |>
    dplyr::mutate(model = nombre, direction = dplyr::case_when(
      !is.na(padj) & padj < umbral_fdr & delta_m > 0 ~ "Higher methylation in asthma",
      !is.na(padj) & padj < umbral_fdr & delta_m < 0 ~ "Lower methylation in asthma",
      TRUE ~ "Not significant"))})
stopifnot(all(vapply(resultados_modelos, nrow, integer(1)) == nrow(matriz_m)), all(vapply(resultados_modelos, function(x) setequal(x$cpg_id, rownames(matriz_m)), logical(1))))
# guardar los modelos y los resultados completos
saveRDS(modelos_limma, file.path(outdir, "limma_fitted_models_n29.rds"))
saveRDS(resultados_modelos, file.path(outdir, "limma_results_all_models_n29.rds"))
resultados_dmp <- dplyr::bind_rows(resultados_modelos)
guardar_tabla(resultados_dmp, "17_differential_methylation_all_models_n29.csv")
# resumir las sondas significativas y exploratorias
resumen_dmp <- resultados_dmp |>
  dplyr::group_by(model) |>
  dplyr::summarise(
    n_samples = nrow(manifest),
    tested_cpg = dplyr::n(),
    valid_fdr = sum(!is.na(padj)),
    fdr05 = sum(padj < umbral_fdr, na.rm = TRUE),
    fdr10 = sum(padj < umbral_fdr_exp, na.rm = TRUE),
    higher_in_asthma = sum(padj < umbral_fdr & delta_m > 0, na.rm = TRUE),
    lower_in_asthma = sum(padj < umbral_fdr & delta_m < 0, na.rm = TRUE),
    min_pvalue = min(pvalue, na.rm = TRUE),
    min_fdr = min(padj, na.rm = TRUE),
    .groups = "drop"
  )
print(resumen_dmp, n = Inf, width = Inf)
guardar_tabla(resumen_dmp, "18_differential_methylation_summary_n29.csv")
cpg_significativas <- resultados_dmp |>
  dplyr::filter(!is.na(padj), padj < umbral_fdr)
cpg_exploratorias <- resultados_dmp |>
  dplyr::filter(!is.na(padj), padj < umbral_fdr_exp)
guardar_tabla(cpg_significativas, "19_significant_cpgs_fdr05_n29.csv")
guardar_tabla(cpg_exploratorias, "20_exploratory_cpgs_fdr10_n29.csv")
# evaluar las distribuciones de los p-values
p_pvalues <- ggplot(resultados_dmp |> dplyr::filter(is.finite(pvalue)), aes(pvalue)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "#315C96", color = "white") +
  facet_wrap(~model, scales = "free_y") +
  labs(title = "Differential methylation p-value distributions", subtitle = "Limma empirical Bayes | Filtered CpG probes", x = "Unadjusted p-value", y = "Number of CpG probes") +
  theme_classic(base_size = 12)
print(p_pvalues)
guardar_figura(p_pvalues, "11_methylation_pvalue_distributions_n29", 12, 7)
# generar los volcano plots con los efectos ajustados de m-values
crear_volcano <- function(datos, nombre_modelo) {
  datos <- datos |>
    dplyr::mutate(
      log_pvalue = -log10(pmax(pvalue, .Machine$double.xmin)),
      significance = dplyr::case_when(
        !is.na(padj) & padj < umbral_fdr & delta_m > 0 ~ "Higher in asthma (FDR < 0.05)",
        !is.na(padj) & padj < umbral_fdr & delta_m < 0 ~ "Lower in asthma (FDR < 0.05)",
        !is.na(padj) & padj < umbral_fdr_exp ~ "Exploratory (FDR 0.05-0.10)",
        TRUE ~ "Not significant"))
  etiquetas <- datos |>
    dplyr::filter(!is.na(padj), padj < umbral_fdr_exp, delta_m != 0) |>
    dplyr::group_by(sign = delta_m > 0) |>
    dplyr::slice_min(padj, n = 5, with_ties = FALSE) |>
    dplyr::ungroup()
  ggplot(datos, aes(delta_m, log_pvalue, color = significance)) +
    geom_point(alpha = 0.6, size = 0.9) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    ggrepel::geom_text_repel(data = etiquetas, aes(label = cpg_id), size = 3, max.overlaps = Inf, seed = 123, show.legend = FALSE) +
    scale_color_manual(values = c("Higher in asthma (FDR < 0.05)" = "#315C96", "Lower in asthma (FDR < 0.05)" = "#C76C59", "Exploratory (FDR 0.05-0.10)" = "#67A58B", "Not significant" = "grey75")) +
    labs(title = "Differential DNA methylation in asthma", subtitle = sprintf("%s | n = 29 | FDR < 0.05: %d | FDR < 0.10: %d", nombre_modelo, sum(datos$padj < umbral_fdr, na.rm = TRUE), sum(datos$padj < umbral_fdr_exp, na.rm = TRUE)), x = "Adjusted M-value difference (Asthma vs Control)", y = "-log10(unadjusted p-value)", color = "Statistical evidence", caption = "Effect estimates and p-values are obtained from the same limma model.") +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")
}
purrr::iwalk(resultados_modelos, function(datos, nombre) {
  nombre_archivo <- nombre |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_")
  p <- crear_volcano(datos, nombre)
  print(p)
  guardar_figura(p, paste0("12_methylation_volcano_", nombre_archivo, "_n29"), 11, 7)})
# visualizar los resultados en la escala biologica de beta-values
p_delta_beta <- resultados_modelos[["Primary model"]] |>
  dplyr::mutate(significance = if_else(!is.na(padj) & padj < umbral_fdr, "FDR < 0.05", "Not significant")) |>
  ggplot(aes(delta_beta, delta_m, color = significance)) +
  geom_point(alpha = 0.5, size = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("FDR < 0.05" = "#315C96", "Not significant" = "grey75")) +
  labs(title = "Adjusted M-value effects and descriptive beta differences", subtitle = "Primary differential methylation model | n = 29", x = "Unadjusted mean beta difference (Asthma - Control)", y = "Adjusted M-value difference", color = NULL) +
  theme_classic(base_size = 12)
print(p_delta_beta)
guardar_figura(p_delta_beta, "13_methylation_mvalue_beta_effects_n29", 10, 7)
# 4. comparar la robustez de los modelos estadisticos
# comparar todos los modelos secundarios con el modelo principal
tabla_base <- resultados_modelos[["Primary model"]] |>
  dplyr::select(cpg_id, delta_m_primary = delta_m, pvalue_primary = pvalue, padj_primary = padj)
modelos_secundarios <- setdiff(names(resultados_modelos), "Primary model")
comparacion_modelos <- purrr::map_dfr(modelos_secundarios, function(nombre) {
  resultados_modelos[[nombre]] |>
    dplyr::select(cpg_id, delta_m_adjusted = delta_m, pvalue_adjusted = pvalue, padj_adjusted = padj) |>
    dplyr::inner_join(tabla_base, by = "cpg_id") |>
    dplyr::mutate(
      model = nombre,
      significant_primary = !is.na(padj_primary) & padj_primary < umbral_fdr,
      significant_adjusted = !is.na(padj_adjusted) & padj_adjusted < umbral_fdr,
      same_direction = sign(delta_m_primary) == sign(delta_m_adjusted),
      persistent = significant_primary & significant_adjusted & same_direction,
      delta_effect = delta_m_adjusted - delta_m_primary,
      status = dplyr::case_when(
        persistent ~ "Persistent",
        significant_primary & significant_adjusted & !same_direction ~ "Reversed direction",
        significant_primary & !significant_adjusted ~ "Lost significance",
        !significant_primary & significant_adjusted ~ "Newly significant",
        TRUE ~ "Not significant in either model"))})
resumen_robustez <- comparacion_modelos |>
  dplyr::group_by(model) |>
  dplyr::summarise(
    n_cpg = dplyr::n(),
    spearman_effect_correlation = cor(delta_m_primary, delta_m_adjusted, method = "spearman"),
    significant_primary = sum(significant_primary),
    significant_adjusted = sum(significant_adjusted),
    persistent = sum(persistent),
    lost_significance = sum(status == "Lost significance"),
    newly_significant = sum(status == "Newly significant"),
    reversed_direction = sum(status == "Reversed direction"),
    .groups = "drop")
print(resumen_robustez, n = Inf, width = Inf)
guardar_tabla(comparacion_modelos, "21_methylation_model_comparison_n29.csv")
guardar_tabla(resumen_robustez, "22_methylation_model_robustness_n29.csv")
# identificar las sondas persistentes entre los tres modelos principales
nombres_principales <- c("Primary model", "BAL-adjusted model", "Age/sex-adjusted model")
cpg_persistentes <- resultados_dmp |>
  dplyr::filter(model %in% nombres_principales) |>
  dplyr::group_by(cpg_id) |>
  dplyr::summarise(
    n_models = dplyr::n(),
    significant_all = all(!is.na(padj) & padj < umbral_fdr),
    same_direction = dplyr::n_distinct(sign(delta_m)) == 1,
    .groups = "drop"
  ) |>
  dplyr::filter(n_models == length(nombres_principales), significant_all, same_direction)
print(cpg_persistentes, n = Inf)
guardar_tabla(cpg_persistentes, "23_persistent_cpgs_all_primary_models_n29.csv")
# visualizar la concordancia de los efectos
p_comparacion <- ggplot(comparacion_modelos, aes(delta_m_primary, delta_m_adjusted)) +
  geom_point(color = "grey65", alpha = 0.4, size = 0.7) +
  geom_point(data = comparacion_modelos |> dplyr::filter(significant_primary | significant_adjusted), aes(color = status), size = 1.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#315C96") +
  facet_wrap(~model) +
  labs(title = "Robustness of differential methylation effects", subtitle = "Comparison of primary and covariate-adjusted limma models", x = "Primary model M-value difference", y = "Adjusted model M-value difference", color = "Statistical evidence") +
  theme_classic(base_size = 12)
print(p_comparacion)
guardar_figura(p_comparacion, "14_methylation_model_effect_comparison_n29", 13, 7)
# 5. anotar e interpretar las sondas de metilacion
# recuperar la anotacion genomica de la plataforma original
tabla_gpl <- GEOquery::Table(GEOquery::getGEO("GPL13534"))
columnas_anotacion <- c("ID", "CHR", "MAPINFO", "UCSC_RefGene_Name", "UCSC_RefGene_Group")
stopifnot(all(columnas_anotacion %in% names(tabla_gpl)))
anotacion_cpg <- tabla_gpl |>
  dplyr::filter(ID %in% rownames(matriz_m)) |>
  dplyr::select(dplyr::all_of(columnas_anotacion), dplyr::any_of(c("Relation_to_UCSC_CpG_Island", "UCSC_CpG_Islands_Name"))) |>
  dplyr::distinct(ID, .keep_all = TRUE) |>
  dplyr::rename(cpg_id = ID)
stopifnot(!anyDuplicated(anotacion_cpg$cpg_id))
# comprobar la cobertura de la anotacion
resumen_anotacion <- tibble(
  n_cpg_tested = nrow(matriz_m),
  n_cpg_annotated = sum(rownames(matriz_m) %in% anotacion_cpg$cpg_id),
  annotation_coverage_pct = 100 * mean(rownames(matriz_m) %in% anotacion_cpg$cpg_id))
print(resumen_anotacion)
guardar_tabla(anotacion_cpg, "24_cpg_platform_annotation_n29.csv")
guardar_tabla(resumen_anotacion, "25_cpg_annotation_summary_n29.csv")
# anotar los resultados sin modificar los valores estadisticos
resultados_anotados <- resultados_dmp |>
  dplyr::left_join(anotacion_cpg, by = "cpg_id")
stopifnot(nrow(resultados_anotados) == nrow(resultados_dmp))
guardar_tabla(resultados_anotados, "26_differential_methylation_annotated_n29.csv")
guardar_tabla(resultados_anotados |> dplyr::filter(!is.na(padj), padj < umbral_fdr), "27_significant_cpgs_annotated_n29.csv")
guardar_tabla(resultados_anotados |> dplyr::filter(!is.na(padj), padj < umbral_fdr_exp), "28_exploratory_cpgs_annotated_n29.csv")
# resumir las sondas con mayor evidencia estadistica
top_cpgs <- resultados_anotados |>
  dplyr::filter(is.finite(pvalue), delta_m != 0) |>
  dplyr::mutate(effect_direction = if_else(delta_m > 0, "Higher in asthma", "Lower in asthma")) |>
  dplyr::group_by(model, effect_direction) |>
  dplyr::slice_min(pvalue, n = 10, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::mutate(evidence = dplyr::case_when(
    !is.na(padj) & padj < umbral_fdr ~ "Significant",
    !is.na(padj) & padj < umbral_fdr_exp ~ "Exploratory",
    TRUE ~ "Not significant"))
print(top_cpgs |> dplyr::select(model, cpg_id, UCSC_RefGene_Name, delta_m, delta_beta, padj, evidence), n = Inf)
guardar_tabla(top_cpgs, "29_top_cpgs_by_direction_n29.csv")
# evaluar las cpg significativas o exploratorias entre cohortes
cpgs_visualizar <- resultados_anotados |>
  dplyr::filter(model == "Primary model", !is.na(padj), padj < umbral_fdr_exp) |>
  dplyr::arrange(padj, pvalue) |>
  dplyr::slice_head(n = 10)
if (nrow(cpgs_visualizar) > 0) {
  datos_cpg <- matriz_beta[cpgs_visualizar$cpg_id, , drop = FALSE] |>
    as.data.frame() |>
    tibble::rownames_to_column("cpg_id") |>
    tidyr::pivot_longer(-cpg_id, names_to = "methylation_gsm", values_to = "beta") |>
    dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group, recruitment_source), by = "methylation_gsm")
  efectos_cohorte <- datos_cpg |>
    dplyr::group_by(cpg_id, recruitment_source, rnaseq_group) |>
    dplyr::summarise(mean_beta = mean(beta), .groups = "drop") |>
    tidyr::pivot_wider(names_from = rnaseq_group, values_from = mean_beta) |>
    dplyr::mutate(delta_beta = Asthma - Control)
  print(efectos_cohorte, n = Inf)
  guardar_tabla(efectos_cohorte, "30_exploratory_cpg_cohort_effects_n29.csv")
  p_cohortes <- ggplot(datos_cpg, aes(rnaseq_group, beta, color = rnaseq_group)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.15) +
    geom_jitter(width = 0.12, size = 1.7) +
    facet_grid(cpg_id ~ recruitment_source, scales = "free_y") +
    scale_color_manual(values = colores) +
    labs(title = "Exploratory CpG methylation by recruitment cohort", subtitle = "Up to ten CpGs selected at genome-wide FDR < 0.10", x = NULL, y = "Derived DNA methylation beta value", caption = "Each point represents one participant. Cohort-stratified differences are descriptive and exploratory.") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none")
  print(p_cohortes)
  guardar_figura(p_cohortes, "15_exploratory_cpgs_by_cohort_n29", 10, max(5, 1.5 * nrow(cpgs_visualizar) + 2))
} else {
  message("No primary-model CpG probes reached FDR < 0.10. Exploratory cohort plots were not generated.")}
# 6. resumir los resultados y documentar la reproducibilidad
tabla_modelos <- resumen_dmp |>
  dplyr::transmute(
    Model = model,
    Samples = n_samples,
    `Tested CpGs` = tested_cpg,
    `FDR < 0.05` = fdr05,
    `FDR < 0.10` = fdr10,
    Higher = higher_in_asthma,
    Lower = lower_in_asthma,
    `Minimum FDR` = signif(min_fdr, 3))
guardar_tabla_jpg(tabla_modelos, "18_methylation_main_results_n29", 14)
tabla_robustez <- resumen_robustez |>
  dplyr::transmute(
    Model = model,
    `Spearman rho` = round(spearman_effect_correlation, 3),
    `Significant primary` = significant_primary,
    `Significant adjusted` = significant_adjusted,
    Persistent = persistent,
    Lost = lost_significance,
    New = newly_significant)
guardar_tabla_jpg(tabla_robustez, "19_methylation_robustness_summary_n29", 14)
# documentar los parametros y las decisiones metodologicas
parametros <- tibble(
  parameter = c(
    "Dataset",
    "Platform",
    "Initial clinical cohort",
    "Final paired cohort",
    "Asthma samples",
    "Control samples",
    "Processed data input",
    "Raw data source",
    "Raw normalization",
    "Detection p-value threshold",
    "Maximum failed sample fraction per probe",
    "Maximum failed probe fraction per sample",
    "Invalid raw intensity filter",
    "Non-finite M-value filter",
    "Variance filter",
    "Beta-value transformation",
    "PCA probes",
    "PCA scaling",
    "Statistical method",
    "Multiple testing correction",
    "Primary FDR threshold",
    "Exploratory FDR threshold",
    "Annotation platform",
    "Integration analysis"),
  value = c(
    "GSE201872",
    "GPL13534 / Illumina HumanMethylation450K",
    "31",
    "29",
    as.character(sum(manifest$rnaseq_group == "Asthma")),
    as.character(sum(manifest$rnaseq_group == "Control")),
    "Previously processed normalized M-values; complete-case n31 input subset to n29",
    "Individual Red and Green IDAT files from GEO",
    "None; raw intensities used for additional technical QC only",
    as.character(umbral_detection),
    as.character(max_fallo_sonda),
    as.character(max_fallo_muestra),
    "Exclude non-finite or non-positive total signal",
    "Exclude probes containing non-finite M-values",
    "Retain probes with finite positive variance",
    "plogis(M-value * log(2)); derived beta values",
    as.character(n_pca),
    "Centered, not scaled",
    "Limma empirical Bayes; robust = TRUE",
    "Benjamini-Hochberg within each model",
    as.character(umbral_fdr),
    as.character(umbral_fdr_exp),
    "GPL13534 original platform annotation",
    "Not performed in this script"))
guardar_tabla(parametros, "31_methylation_analysis_parameters_n29.csv")
# documentar las formulas de los modelos
formulas_export <- purrr::imap_dfr(formulas_modelos, function(formula, nombre) {tibble(model = nombre, formula = paste(deparse(formula), collapse = " "), fitted = nombre %in% modelos_validos)})
guardar_tabla(formulas_export, "32_methylation_model_formulas_n29.csv")
# documentar las versiones de los paquetes
paquetes <- c("tidyverse", "GEOquery", "minfi", "limma", "matrixStats", "ggplot2", "ggrepel", "gridExtra", "statmod", "IlluminaHumanMethylation450kmanifest", "IlluminaHumanMethylation450kanno.ilmn12.hg19")
versiones <- tibble(package = paquetes, version = vapply(paquetes, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_, character(1)))
guardar_tabla(versiones, "33_methylation_package_versions_n29.csv")
writeLines(R.version.string, file.path(tabdir, "methylation_R_version_n29.txt"))
# verificar los resultados definitivos
stopifnot(
  identical(rownames(matriz_m), rownames(matriz_beta)),
  identical(colnames(matriz_m), manifest$methylation_gsm),
  all(matrixStats::rowVars(matriz_m) > 0),
  all(is.finite(matriz_m)),
  all(resultados_dmp$cpg_id %in% rownames(matriz_m)),
  all(resumen_dmp$tested_cpg == nrow(matriz_m)))
print(resumen_dmp, n = Inf, width = Inf)
print(resumen_robustez, n = Inf, width = Inf)


# exportar las tablas adicionales de metilacion diferencial
guardar_tabla_jpg(diagnostico_modelos, "20_methylation_model_diagnostics_n29", ancho = 15, titulo = "Differential methylation model diagnostics", nota = "Non-estimable models were excluded from differential methylation testing.")

guardar_tabla_jpg(resumen_anotacion, "21_cpg_annotation_summary_n29", ancho = 13, titulo = "CpG platform annotation summary")

tabla_top_cpgs <- top_cpgs |> dplyr::group_by(model, effect_direction) |> dplyr::slice_min(pvalue, n = 5, with_ties = FALSE) |> dplyr::ungroup() |> dplyr::transmute(Model = model, CpG = cpg_id, Gene = stringr::str_wrap(UCSC_RefGene_Name, width = 24), Direction = effect_direction, `Delta M` = round(delta_m, 3), `Delta beta (pp)` = round(delta_beta * 100, 3), `P-value` = signif(pvalue, 3), FDR = signif(padj, 3), Evidence = evidence)

purrr::walk(unique(tabla_top_cpgs$Model), function(nombre) {
  tabla <- tabla_top_cpgs |> dplyr::filter(Model == nombre) |> dplyr::select(-Model)
  guardar_tabla_jpg(tabla, paste0("22_top_cpgs_", gsub("[^a-z0-9]+", "_", tolower(nombre)), "_n29"), ancho = 17, titulo = paste("Top ranked CpGs:", nombre), nota = "Ranking based on nominal P-values. These CpGs do not meet the FDR significance threshold in the current analysis. Delta beta is unadjusted.")
})
