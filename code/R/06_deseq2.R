# 1. preparar el entorno y cargar los datos
library(tidyverse)
library(DESeq2)
library(EnhancedVolcano)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/gene_expression"
figdir <- file.path(outdir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# cargar los datos despues del control de calidad
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE)
txi <- readRDS(file.path(outdir, "tximport_gene_counts_n29.rds"))

stopifnot(nrow(manifest) == 29, ncol(txi$counts) == 29, !anyDuplicated(manifest$srr), !anyDuplicated(manifest$geo_id))
stopifnot(identical(manifest$srr, colnames(txi$counts)), identical(dimnames(txi$counts), dimnames(txi$abundance)), identical(dimnames(txi$counts), dimnames(txi$length)))
stopifnot(!any(manifest$srr %in% c("SRR19020907", "SRR19020966")))

dim(txi$counts)
table(manifest$rnaseq_group)

# definir las funciones para guardar los resultados
guardar_tabla <- function(datos, nombre) readr::write_csv(datos, file.path(outdir, nombre))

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

guardar_figura <- function(p, nombre, ancho = 10, alto = 7) {
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".png")), plot = if (inherits(p, "ggplot")) p + tema_figuras else p, width = ancho, height = alto, dpi = 300, bg = "white")
}

# guardar las tablas como imagenes
# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, titulo = NULL, ancho = 12, alto = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}

# 2. preparar los metadatos y definir los modelos
metadata <- manifest |>
  dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex), age = as.numeric(age), bal_eos_pct = as.numeric(bal_eos_pct))

coldata <- as.data.frame(metadata)
rownames(coldata) <- coldata$srr

variables_modelo <- c("rnaseq_group", "recruitment_source", "age", "sex", "bal_eos_pct")

stopifnot(nrow(coldata) == 29, identical(rownames(coldata), colnames(txi$counts)), !anyNA(coldata[, variables_modelo]))
stopifnot(all(is.finite(coldata$age)), all(is.finite(coldata$bal_eos_pct)), all(coldata$bal_eos_pct >= 0 & coldata$bal_eos_pct <= 100))
stopifnot(sum(coldata$rnaseq_group == "Asthma") == 14, sum(coldata$rnaseq_group == "Control") == 15)

# evaluar la distribucion de las covariables
table(coldata$recruitment_source, coldata$rnaseq_group)
table(coldata$sex, coldata$rnaseq_group)

resumen_clinico <- metadata |>
  dplyr::group_by(rnaseq_group) |>
  dplyr::summarise(n = dplyr::n(), median_age = median(age), q1_age = quantile(age, 0.25), q3_age = quantile(age, 0.75), median_bal_pct = median(bal_eos_pct), q1_bal_pct = quantile(bal_eos_pct, 0.25), q3_bal_pct = quantile(bal_eos_pct, 0.75), min_bal_pct = min(bal_eos_pct), max_bal_pct = max(bal_eos_pct), .groups = "drop")

print(resumen_clinico, width = Inf)

# definir los tres modelos estadisticos
diseno_base <- ~ recruitment_source + rnaseq_group
diseno_bal <- ~ recruitment_source + bal_eos_pct + rnaseq_group
diseno_edad_sexo <- ~ recruitment_source + age + sex + rnaseq_group

disenos <- list("Primary model" = diseno_base, "BAL-adjusted model" = diseno_bal, "Age/sex-adjusted model" = diseno_edad_sexo)

# verificar el rango y los grados de libertad
diagnostico_modelos <- purrr::imap_dfr(disenos, function(diseno, nombre) {
  matriz <- model.matrix(diseno, data = coldata)
  rango <- qr(matriz)$rank
  tibble(model = nombre, n_samples = nrow(matriz), n_parameters = ncol(matriz), matrix_rank = rango, residual_df = nrow(matriz) - rango, full_rank = rango == ncol(matriz), condition_number_scaled = if (rango == ncol(matriz)) kappa(cbind(Intercept = 1, scale(matriz[, -1, drop = FALSE])), exact = TRUE) else Inf)
})

print(diagnostico_modelos, width = Inf)
stopifnot(all(diagnostico_modelos$n_samples == 29), all(diagnostico_modelos$full_rank), all(diagnostico_modelos$residual_df > 0))

# evaluar la asociacion entre eosinofilos y el grupo clinico
modelo_covariables_bal <- stats::lm(bal_eos_pct ~ recruitment_source + rnaseq_group, data = coldata)
summary(modelo_covariables_bal)

guardar_tabla(metadata, "01_rnaseq_sample_metadata_n29.csv")
guardar_tabla(resumen_clinico, "02_rnaseq_clinical_covariates_n29.csv")
guardar_tabla(diagnostico_modelos, "03_deseq2_design_diagnostics_n29.csv")

# 3. filtrar los genes y ajustar los modelos deseq2
dds <- DESeq2::DESeqDataSetFromTximport(txi, colData = coldata, design = diseno_base)

n_genes_original <- nrow(dds)
min_muestras <- min(table(coldata$rnaseq_group))

# conservar genes con al menos 10 conteos en 14 muestras
genes_incluidos <- rowSums(DESeq2::counts(dds) >= 10) >= min_muestras
dds <- dds[genes_incluidos, ]

stopifnot(ncol(dds) == 29, nrow(dds) > 0)

resumen_filtrado <- tibble(n_samples = ncol(dds), minimum_count = 10L, minimum_samples = as.integer(min_muestras), genes_before_filtering = n_genes_original, genes_removed = sum(!genes_incluidos), genes_retained = nrow(dds))

print(resumen_filtrado, width = Inf)

guardar_tabla(resumen_filtrado, "04_deseq2_gene_prefiltering_n29.csv")
saveRDS(dds, file.path(outdir, "dds_prefiltered_n29.rds"))

# ajustar los modelos con las mismas muestras y genes
ajustar_modelo <- function(datos, diseno) {
  DESeq2::design(datos) <- diseno
  DESeq2::DESeq(datos)
}

dds_base <- ajustar_modelo(dds, diseno_base)
dds_bal <- ajustar_modelo(dds, diseno_bal)
dds_edad_sexo <- ajustar_modelo(dds, diseno_edad_sexo)

stopifnot(ncol(dds_base) == 29, identical(dimnames(dds_base), dimnames(dds_bal)), identical(dimnames(dds_base), dimnames(dds_edad_sexo)))

DESeq2::resultsNames(dds_base)
DESeq2::resultsNames(dds_bal)
DESeq2::resultsNames(dds_edad_sexo)

saveRDS(dds_base, file.path(outdir, "dds_fitted_primary_n29.rds"))
saveRDS(dds_bal, file.path(outdir, "dds_fitted_bal_adjusted_n29.rds"))
saveRDS(dds_edad_sexo, file.path(outdir, "dds_fitted_age_sex_adjusted_n29.rds"))

# 4. calcular y anotar la expresion diferencial
# extraer el contraste asma vs control
extraer_resultados <- function(modelo) DESeq2::results(modelo, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.05)

res_base <- extraer_resultados(dds_base)
res_bal <- extraer_resultados(dds_bal)
res_edad_sexo <- extraer_resultados(dds_edad_sexo)

summary(res_base)
summary(res_bal)
summary(res_edad_sexo)

saveRDS(res_base, file.path(outdir, "deseq2_results_primary_n29.rds"))
saveRDS(res_bal, file.path(outdir, "deseq2_results_bal_adjusted_n29.rds"))
saveRDS(res_edad_sexo, file.path(outdir, "deseq2_results_age_sex_adjusted_n29.rds"))

# anotar los identificadores ensembl
ids_ensembl <- unique(sub("\\..*$", "", rownames(dds)))
ids_validos <- intersect(ids_ensembl, AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL"))

anotar_genes <- function(columna) AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = ids_validos, column = columna, keytype = "ENSEMBL", multiVals = "first")

simbolos <- anotar_genes("SYMBOL")
nombres <- anotar_genes("GENENAME")
entrez <- anotar_genes("ENTREZID")

# organizar y clasificar los resultados
preparar_de <- function(resultados) {
  as.data.frame(resultados) |>
    tibble::rownames_to_column("gene_id") |>
    tibble::as_tibble() |>
    dplyr::mutate(ensembl_id = sub("\\..*$", "", gene_id), gene_symbol = unname(simbolos[ensembl_id]), gene_name = unname(nombres[ensembl_id]), entrez_id = unname(entrez[ensembl_id])) |>
    dplyr::mutate(direction = dplyr::case_when(
      is.na(padj) ~ "FDR unavailable",
      padj < 0.05 & log2FoldChange > 0 ~ "Up in Asthma",
      padj < 0.05 & log2FoldChange < 0 ~ "Down in Asthma",
      TRUE ~ "Not significant")) |>
    dplyr::relocate(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id) |>
    dplyr::arrange(padj)
}

tabla_base <- preparar_de(res_base)
tabla_bal <- preparar_de(res_bal)
tabla_edad_sexo <- preparar_de(res_edad_sexo)

resumen_anotacion <- tibble(total_genes = nrow(tabla_base), annotated_symbols = sum(!is.na(tabla_base$gene_symbol)), annotated_names = sum(!is.na(tabla_base$gene_name)), annotated_entrez = sum(!is.na(tabla_base$entrez_id)), symbol_annotation_pct = 100 * mean(!is.na(tabla_base$gene_symbol)))

print(resumen_anotacion, width = Inf)

# seleccionar los genes diferencialmente expresados
deg_base <- tabla_base |> dplyr::filter(padj < 0.05)
deg_bal <- tabla_bal |> dplyr::filter(padj < 0.05)
deg_edad_sexo <- tabla_edad_sexo |> dplyr::filter(padj < 0.05)

resultados_modelos <- list("Primary model" = tabla_base, "BAL-adjusted model" = tabla_bal, "Age/sex-adjusted model" = tabla_edad_sexo)

# resumir los resultados de los tres modelos
resumen_modelos <- purrr::imap_dfr(resultados_modelos, function(datos, nombre) {
  tibble(model = nombre, n_samples = nrow(coldata), total_genes = nrow(datos), genes_with_pvalue = sum(!is.na(datos$pvalue)), genes_with_fdr = sum(!is.na(datos$padj)), genes_without_fdr = sum(is.na(datos$padj)), significant_fdr05 = sum(datos$padj < 0.05, na.rm = TRUE), upregulated = sum(datos$direction == "Up in Asthma"), downregulated = sum(datos$direction == "Down in Asthma"))
})

print(resumen_modelos, width = Inf)

guardar_tabla(resumen_anotacion, "05_gene_annotation_summary_n29.csv")
guardar_tabla(tabla_base, "06_deseq2_primary_n29.csv")
guardar_tabla(tabla_bal, "07_deseq2_bal_adjusted_n29.csv")
guardar_tabla(tabla_edad_sexo, "08_deseq2_age_sex_adjusted_n29.csv")
guardar_tabla(deg_base, "09_significant_genes_primary_n29.csv")
guardar_tabla(deg_bal, "10_significant_genes_bal_adjusted_n29.csv")
guardar_tabla(deg_edad_sexo, "11_significant_genes_age_sex_adjusted_n29.csv")
guardar_tabla(resumen_modelos, "12_deseq2_model_summary_n29.csv")

# 5. comparar los resultados de los tres modelos
# comparar el modelo principal con los modelos ajustados
comparar_modelos <- function(datos_base, datos_ajustados, nombre) {
  datos_base |>
    dplyr::select(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id, log2fc_base = log2FoldChange, lfcse_base = lfcSE, padj_base = padj) |>
    dplyr::inner_join(datos_ajustados |> dplyr::select(gene_id, log2fc_adjusted = log2FoldChange, lfcse_adjusted = lfcSE, padj_adjusted = padj), by = "gene_id", relationship = "one-to-one") |>
    dplyr::mutate(comparison = nombre, significant_base = !is.na(padj_base) & padj_base < 0.05, significant_adjusted = !is.na(padj_adjusted) & padj_adjusted < 0.05, same_direction = sign(log2fc_base) == sign(log2fc_adjusted), delta_log2fc = log2fc_adjusted - log2fc_base, delta_lfcse = lfcse_adjusted - lfcse_base) |>
    dplyr::mutate(attenuation_pct = dplyr::if_else(abs(log2fc_base) > 0 & same_direction, 100 * (1 - abs(log2fc_adjusted) / abs(log2fc_base)), NA_real_)) |>
    dplyr::mutate(status = dplyr::case_when(
      is.na(padj_base) | is.na(padj_adjusted) ~ "FDR unavailable",
      significant_base & significant_adjusted & same_direction ~ "Significant in both",
      significant_base & significant_adjusted & !same_direction ~ "Reversed direction",
      significant_base & !significant_adjusted ~ "Lost significance",
      !significant_base & significant_adjusted ~ "Newly significant",
      TRUE ~ "Not significant in either")) |>
    dplyr::arrange(padj_base)
}

comparacion_bal <- comparar_modelos(tabla_base, tabla_bal, "BAL adjustment")
comparacion_edad_sexo <- comparar_modelos(tabla_base, tabla_edad_sexo, "Age/sex adjustment")

# resumir los cambios de significancia y magnitud
resumen_cambios <- dplyr::bind_rows(comparacion_bal, comparacion_edad_sexo) |>
  dplyr::count(comparison, status, name = "n_genes")

resumen_efectos <- dplyr::bind_rows(comparacion_bal, comparacion_edad_sexo) |>
  dplyr::group_by(comparison) |>
  dplyr::summarise(spearman_all_genes = cor(log2fc_base, log2fc_adjusted, method = "spearman", use = "complete.obs"), primary_deg = sum(significant_base), persistent_deg = sum(significant_base & significant_adjusted & same_direction, na.rm = TRUE), median_attenuation_primary_deg = median(attenuation_pct[significant_base], na.rm = TRUE), median_delta_lfcse_primary_deg = median(delta_lfcse[significant_base], na.rm = TRUE), .groups = "drop")

print(resumen_cambios, n = Inf)
print(resumen_efectos, width = Inf)

# identificar los genes persistentes, perdidos y nuevos
genes_persistentes_bal <- comparacion_bal |> dplyr::filter(status == "Significant in both") |> dplyr::arrange(padj_adjusted)
genes_persistentes_edad_sexo <- comparacion_edad_sexo |> dplyr::filter(status == "Significant in both") |> dplyr::arrange(padj_adjusted)

genes_perdidos_bal <- comparacion_bal |> dplyr::filter(status == "Lost significance") |> dplyr::arrange(desc(attenuation_pct))
genes_perdidos_edad_sexo <- comparacion_edad_sexo |> dplyr::filter(status == "Lost significance") |> dplyr::arrange(desc(attenuation_pct))

genes_nuevos_bal <- comparacion_bal |> dplyr::filter(status == "Newly significant") |> dplyr::arrange(padj_adjusted)
genes_nuevos_edad_sexo <- comparacion_edad_sexo |> dplyr::filter(status == "Newly significant") |> dplyr::arrange(padj_adjusted)

# integrar los resultados de los tres modelos
comparacion_modelos <- tabla_base |>
  dplyr::select(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id, log2fc_base = log2FoldChange, lfcse_base = lfcSE, padj_base = padj) |>
  dplyr::inner_join(tabla_bal |> dplyr::select(gene_id, log2fc_bal = log2FoldChange, lfcse_bal = lfcSE, padj_bal = padj), by = "gene_id", relationship = "one-to-one") |>
  dplyr::inner_join(tabla_edad_sexo |> dplyr::select(gene_id, log2fc_edad_sexo = log2FoldChange, lfcse_edad_sexo = lfcSE, padj_edad_sexo = padj), by = "gene_id", relationship = "one-to-one") |>
  dplyr::mutate(significant_base = !is.na(padj_base) & padj_base < 0.05, significant_bal = !is.na(padj_bal) & padj_bal < 0.05, significant_edad_sexo = !is.na(padj_edad_sexo) & padj_edad_sexo < 0.05) |>
  dplyr::mutate(significant_all = significant_base & significant_bal & significant_edad_sexo, same_direction = sign(log2fc_base) == sign(log2fc_bal) & sign(log2fc_base) == sign(log2fc_edad_sexo), delta_log2fc_bal = log2fc_bal - log2fc_base, delta_log2fc_edad_sexo = log2fc_edad_sexo - log2fc_base) |>
  dplyr::arrange(padj_base)

stopifnot(nrow(comparacion_modelos) == nrow(dds))

# identificar los genes significativos con direccion consistente
genes_persistentes <- comparacion_modelos |>
  dplyr::filter(significant_all, same_direction) |>
  dplyr::mutate(direction = dplyr::if_else(log2fc_base > 0, "Up in Asthma", "Down in Asthma")) |>
  dplyr::arrange(padj_base)

resumen_coincidencia <- comparacion_modelos |>
  dplyr::summarise(Primary = sum(significant_base), BAL_adjusted = sum(significant_bal), Age_sex_adjusted = sum(significant_edad_sexo), Primary_and_BAL = sum(significant_base & significant_bal), Primary_and_Age_sex = sum(significant_base & significant_edad_sexo), BAL_and_Age_sex = sum(significant_bal & significant_edad_sexo), All_three_models = sum(significant_all), All_three_consistent_direction = nrow(genes_persistentes)) |>
  tidyr::pivot_longer(everything(), names_to = "comparison", values_to = "n_genes")

print(resumen_coincidencia, n = Inf)
print(genes_persistentes_bal, n = 20, width = Inf)
print(genes_perdidos_bal, n = 20, width = Inf)
print(genes_persistentes, n = 20, width = Inf)

# guardar las comparaciones
guardar_tabla(comparacion_bal, "14_deseq2_bal_gene_comparison_n29.csv")
guardar_tabla(comparacion_edad_sexo, "15_deseq2_age_sex_gene_comparison_n29.csv")
guardar_tabla(resumen_cambios, "16_deseq2_significance_changes_n29.csv")
guardar_tabla(resumen_efectos, "17_deseq2_effect_comparison_summary_n29.csv")
guardar_tabla(genes_persistentes_bal, "18_genes_persistent_after_bal_adjustment_n29.csv")
guardar_tabla(genes_persistentes_edad_sexo, "19_genes_persistent_after_age_sex_adjustment_n29.csv")
guardar_tabla(genes_perdidos_bal, "20_genes_lost_significance_after_bal_adjustment_n29.csv")
guardar_tabla(genes_perdidos_edad_sexo, "21_genes_lost_significance_after_age_sex_adjustment_n29.csv")
guardar_tabla(genes_nuevos_bal, "22_genes_newly_significant_after_bal_adjustment_n29.csv")
guardar_tabla(genes_nuevos_edad_sexo, "23_genes_newly_significant_after_age_sex_adjustment_n29.csv")
guardar_tabla(comparacion_modelos, "24_deseq2_three_model_comparison_n29.csv")
guardar_tabla(resumen_coincidencia, "25_deseq2_model_overlap_n29.csv")
guardar_tabla(genes_persistentes, "26_significant_genes_all_models_n29.csv")

# 6. generar los ma plots
guardar_ma <- function(resultados, nombre, titulo) {
  grDevices::png(file.path(figdir, paste0(nombre, ".png")), width = 2400, height = 1800, res = 300, bg = "white")
  DESeq2::plotMA(resultados, alpha = 0.05, main = titulo, ylim = c(-7, 7))
  grDevices::dev.off()
}

guardar_ma(res_base, "01_deseq2_ma_plot_primary_n29", "Primary model (n = 29)")
guardar_ma(res_bal, "02_deseq2_ma_plot_bal_adjusted_n29", "BAL-adjusted model (n = 29)")
guardar_ma(res_edad_sexo, "03_deseq2_ma_plot_age_sex_adjusted_n29", "Age/sex-adjusted model (n = 29)")

# 7. generar los volcano plots con enhancedvolcano
# seleccionar los 10 genes mas significativos en cada direccion
seleccionar_top_genes <- function(datos, n = 10) {
  datos |>
    dplyr::filter(direction %in% c("Up in Asthma", "Down in Asthma"), is.finite(log2FoldChange), !is.na(padj)) |>
    dplyr::group_by(direction) |>
    dplyr::slice_min(padj, n = n, with_ties = FALSE) |>
    dplyr::ungroup()
}

top_genes <- purrr::imap_dfr(resultados_modelos, function(datos, nombre) seleccionar_top_genes(datos) |> dplyr::mutate(model = nombre)) |>
  dplyr::select(model, gene_id, gene_symbol, gene_name, baseMean, log2FoldChange, lfcSE, pvalue, padj, direction)

print(top_genes, n = Inf, width = Inf)
guardar_tabla(top_genes, "13_deseq2_top_genes_by_direction_n29.csv")

# definir los colores y los limites comunes
colores_direccion <- c("Not significant" = "grey75", "Down in Asthma" = "#C76C59", "Up in Asthma" = "#315C96")

datos_volcano <- dplyr::bind_rows(resultados_modelos) |> dplyr::filter(is.finite(log2FoldChange), !is.na(padj))

limite_x <- max(abs(datos_volcano$log2FoldChange), 1) * 1.1
limite_y <- max(-log10(pmax(datos_volcano$padj, .Machine$double.xmin)), -log10(0.05)) * 1.15

# generar los volcano plots
crear_volcano <- function(datos, subtitulo, n_etiquetas = 10) {
  datos_plot <- datos |>
    dplyr::filter(is.finite(log2FoldChange), !is.na(padj)) |>
    dplyr::mutate(padj_plot = pmax(padj, .Machine$double.xmin), label = make.unique(dplyr::coalesce(gene_symbol, ensembl_id))) |>
    as.data.frame()
  
  n_up <- sum(datos_plot$direction == "Up in Asthma")
  n_down <- sum(datos_plot$direction == "Down in Asthma")
  
  etiquetas <- seleccionar_top_genes(datos_plot, n_etiquetas)
  colores <- setNames(unname(colores_direccion[datos_plot$direction]), datos_plot$direction)
  
  EnhancedVolcano::EnhancedVolcano(datos_plot, lab = datos_plot$label, x = "log2FoldChange", y = "padj_plot", selectLab = etiquetas$label, pCutoff = 0.05, FCcutoff = 0,
                                   title = "Differential gene expression in asthma",
                                   subtitle = paste0(subtitulo, "\nUp in Asthma: n = ", n_up, " | Down in Asthma: n = ", n_down, " | Total DEGs: n = ", n_up + n_down),
                                   caption = paste0("BH FDR < 0.05 | Up to ", n_etiquetas, " significant genes labelled per direction"),
                                   xlab = "log2 fold change (Asthma vs Control)", ylab = expression(-log[10]~"(adjusted p-value)"),
                                   xlim = c(-limite_x, limite_x), ylim = c(0, limite_y),
                                   colCustom = colores, colAlpha = 0.65, pointSize = 1.7, labSize = 3.5, labCol = "black", labFace = "italic",
                                   drawConnectors = TRUE, widthConnectors = 0.4, colConnectors = "grey45", max.overlaps = Inf,
                                   cutoffLineType = "dashed", cutoffLineCol = "grey65", cutoffLineWidth = 0.5,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, border = "partial", legendPosition = "bottom", legendLabSize = 11, legendIconSize = 3,
                                   titleLabSize = 16, subtitleLabSize = 12, captionLabSize = 10)
}

p_volcano_base <- crear_volcano(tabla_base, "Primary model | Recruitment source adjusted | n = 29")
p_volcano_bal <- crear_volcano(tabla_bal, "BAL eosinophil-adjusted model | n = 29")
p_volcano_edad_sexo <- crear_volcano(tabla_edad_sexo, "Age/sex-adjusted model | n = 29")

print(p_volcano_base)
print(p_volcano_bal)
print(p_volcano_edad_sexo)

guardar_figura(p_volcano_base, "04_deseq2_volcano_primary_n29", 11, 8)
guardar_figura(p_volcano_bal, "05_deseq2_volcano_bal_adjusted_n29", 11, 8)
guardar_figura(p_volcano_edad_sexo, "06_deseq2_volcano_age_sex_adjusted_n29", 11, 8)

# 8. visualizar las diferencias y coincidencias entre modelos
# comparar los cambios de expresion despues de los ajustes
colores_comparacion <- c("FDR unavailable" = "#D9D9D9", "Not significant in either" = "grey75", "Lost significance" = "#C76C59", "Newly significant" = "#67A58B", "Reversed direction" = "#9870B0", "Significant in both" = "#315C96")

crear_comparacion <- function(datos, titulo, etiqueta_y, n_etiquetas = 10) {
  datos_plot <- datos |>
    dplyr::filter(is.finite(log2fc_base), is.finite(log2fc_adjusted)) |>
    dplyr::mutate(plot_status = factor(status, levels = names(colores_comparacion))) |>
    dplyr::arrange(plot_status)
  
  etiquetas <- datos_plot |>
    dplyr::filter(significant_base) |>
    dplyr::mutate(label = dplyr::coalesce(gene_symbol, ensembl_id)) |>
    dplyr::slice_min(padj_base, n = n_etiquetas, with_ties = FALSE)
  
  ggplot2::ggplot(datos_plot, ggplot2::aes(log2fc_base, log2fc_adjusted, color = plot_status)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey85") +
    ggplot2::geom_vline(xintercept = 0, color = "grey85") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
    ggplot2::geom_point(alpha = 0.65, size = 1.5) +
    ggrepel::geom_text_repel(data = etiquetas, ggplot2::aes(label = label), color = "black", size = 3.4, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = colores_comparacion) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = titulo, subtitle = "Comparison of asthma-associated expression effects | n = 29", x = "Primary model log2 fold change", y = etiqueta_y, color = NULL, caption = "The diagonal represents unchanged log2 fold changes after covariate adjustment.") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
}

p_comparacion_bal <- crear_comparacion(comparacion_bal, "Effect of BAL eosinophil adjustment", "BAL-adjusted model log2 fold change")
p_comparacion_edad_sexo <- crear_comparacion(comparacion_edad_sexo, "Effect of age and sex adjustment", "Age/sex-adjusted model log2 fold change")

print(p_comparacion_bal)
print(p_comparacion_edad_sexo)

guardar_figura(p_comparacion_bal, "07_deseq2_bal_effect_comparison_n29", 10, 9)
guardar_figura(p_comparacion_edad_sexo, "08_deseq2_age_sex_effect_comparison_n29", 10, 9)

# visualizar la coincidencia entre los genes significativos
lista_deg <- list("Primary" = deg_base$gene_id, "BAL-adjusted" = deg_bal$gene_id, "Age/sex-adjusted" = deg_edad_sexo$gene_id)

p_venn <- ggVennDiagram::ggVennDiagram(lista_deg, label = "count", label_alpha = 0) +
  ggplot2::scale_fill_gradient(low = "white", high = "#315C96") +
  ggplot2::labs(title = "Overlap of differentially expressed genes", subtitle = "Three DESeq2 models | n = 29 | FDR < 0.05") +
  ggplot2::theme(legend.position = "none")

print(p_venn)
guardar_figura(p_venn, "10_deseq2_deg_overlap_n29", 10, 8)

# 9. exportar las tablas resumen como imagenes
guardar_tabla_jpg(resumen_clinico, "11_clinical_covariates_n29", "Clinical covariates of the RNA-seq cohort", 14)
guardar_tabla_jpg(diagnostico_modelos, "12_model_design_diagnostics_n29", "Statistical model diagnostics", 12)
guardar_tabla_jpg(resumen_filtrado, "13_gene_prefiltering_n29", "RNA-seq gene prefiltering", 12)
guardar_tabla_jpg(resumen_anotacion, "14_gene_annotation_summary_n29", "Gene annotation summary", 12)
guardar_tabla_jpg(resumen_modelos, "15_deseq2_model_summary_n29", "Differential expression across statistical models", 15)
guardar_tabla_jpg(resumen_cambios, "16_deseq2_significance_changes_n29", "Changes in statistical significance after adjustment", 11)
guardar_tabla_jpg(resumen_efectos, "17_deseq2_effect_comparison_n29", "Effect of covariate adjustment", 14)
guardar_tabla_jpg(resumen_coincidencia, "18_deseq2_model_overlap_n29", "Overlap of differentially expressed genes", 9)

# preparar la tabla principal de expresion diferencial
tabla_presentacion <- resumen_modelos |>
  dplyr::select(Model = model, Samples = n_samples, Genes = total_genes, Upregulated = upregulated, Downregulated = downregulated, `Total DEGs` = significant_fdr05)

guardar_tabla_jpg(tabla_presentacion, "19_deseq2_main_results_n29", "Differential gene expression in asthma", 10, 2.5)

# 10. documentar la reproducibilidad
paquetes <- c("tidyverse", "DESeq2", "tximport", "AnnotationDbi", "org.Hs.eg.db", "EnhancedVolcano", "ggrepel", "ggVennDiagram", "gridExtra")
versiones <- tibble(package = paquetes, version = vapply(paquetes, function(p) as.character(packageVersion(p)), character(1)))
print(versiones, n = Inf)
readr::write_csv(versiones, file.path(outdir, "27_rnaseq_package_versions_n29.csv"))
writeLines(R.version.string, file.path(outdir, "rnaseq_R_version_n29.txt"))


# exportar los genes principales para la presentacion
tabla_top_genes <- top_genes |> dplyr::filter(!is.na(padj), padj < 0.05) |> dplyr::group_by(model, direction) |> dplyr::slice_min(padj, n = 5, with_ties = FALSE) |> dplyr::ungroup() |> dplyr::transmute(Model = model, Gene = gene_symbol, Direction = direction, `Log2 fold change` = round(log2FoldChange, 3), `P-value` = signif(pvalue, 3), FDR = signif(padj, 3))

purrr::walk(unique(tabla_top_genes$Model), function(nombre) {
  tabla <- tabla_top_genes |> dplyr::filter(Model == nombre) |> dplyr::select(-Model)
  guardar_tabla_jpg(tabla, paste0("22_top_genes_", gsub("[^a-z0-9]+", "_", tolower(nombre)), "_n29"), titulo = paste("Top differentially expressed genes:", nombre), ancho = 13)
})

# conservar los identificadores ensembl de los genes persistentes
tabla_persistentes_final <- genes_persistentes |> dplyr::transmute(Gene = gene_symbol, `Ensembl ID` = ensembl_id, `Primary log2FC` = round(log2fc_base, 3), `Primary FDR` = signif(padj_base, 3), `BAL log2FC` = round(log2fc_bal, 3), `BAL FDR` = signif(padj_bal, 3), `Age/sex log2FC` = round(log2fc_edad_sexo, 3), `Age/sex FDR` = signif(padj_edad_sexo, 3))

guardar_tabla_jpg(tabla_persistentes_final, "23_persistent_genes_all_models_n29", titulo = "Persistent differentially expressed genes", ancho = 17)
