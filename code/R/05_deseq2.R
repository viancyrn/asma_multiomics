# 1. preparar el entorno y las muestras
library(tidyverse)
library(DESeq2)
library(tximport)
library(jsonlite)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ggrepel)

setwd("/Volumes/BACKUPS/asma_multiomics")

outdir <- "results/gene_expression"
figdir <- file.path(outdir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

colores <- c(Control = "#C76C59", Asthma = "#315C96")
guardar_tabla <- function(x, nombre) write.csv(x, file.path(outdir, nombre), row.names = FALSE)
guardar_figura <- function(p, nombre, ancho = 9, alto = 6) {
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".png")), p, width = ancho, height = alto, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".pdf")), p, width = ancho, height = alto, bg = "white")
}

# cargar las cuantificaciones y el manifiesto de las 31 muestras
txi <- readRDS(file.path(outdir, "tximport_gene_counts_n31.rds"))
manifest <- read.csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", stringsAsFactors = FALSE)

stopifnot(
  nrow(manifest) == 31,
  !anyDuplicated(manifest$srr),
  setequal(manifest$srr, colnames(txi$counts)),
  all(c("rnaseq_group", "recruitment_source", "age", "sex") %in% names(manifest))
)

# alinear los metadatos con las columnas de tximport
coldata <- manifest[match(colnames(txi$counts), manifest$srr), , drop = FALSE]
rownames(coldata) <- coldata$srr

coldata$rnaseq_group <- factor(coldata$rnaseq_group, levels = c("Control", "Asthma"))
coldata$recruitment_source <- factor(coldata$recruitment_source)
coldata$sex <- factor(coldata$sex)
coldata$age <- as.numeric(coldata$age)

stopifnot(
  identical(rownames(coldata), colnames(txi$counts)),
  !anyNA(coldata[, c("rnaseq_group", "recruitment_source", "age", "sex")]),
  qr(model.matrix(~ recruitment_source + rnaseq_group, data = coldata))$rank == ncol(model.matrix(~ recruitment_source + rnaseq_group, data = coldata)),
  qr(model.matrix(~ recruitment_source + age + sex + rnaseq_group, data = coldata))$rank == ncol(model.matrix(~ recruitment_source + age + sex + rnaseq_group, data = coldata))
)

print(table(coldata$rnaseq_group, coldata$recruitment_source))
guardar_tabla(coldata |> tibble::rownames_to_column("sample"), "01_rnaseq_sample_metadata_n31.csv")

# 2. preparar los modelos deseq2
# reconstruir el conjunto original utilizando las longitudes de tximport
dds_base <- DESeq2::DESeqDataSetFromTximport(
  txi,
  colData = coldata,
  design = ~ recruitment_source + rnaseq_group
)

# aplicar el mismo filtrado de expresion del analisis original
min_samples <- min(table(coldata$rnaseq_group))
keep <- rowSums(DESeq2::counts(dds_base) >= 10) >= min_samples
dds_base <- dds_base[keep, ]

stopifnot(nrow(dds_base) == 17103, ncol(dds_base) == 31)

# verificar que las longitudes originales siguen disponibles
stopifnot(
  !is.null(SummarizedExperiment::assays(dds_base)[["avgTxLength"]]) ||
    !is.null(DESeq2::normalizationFactors(dds_base)) ||
    !is.null(SummarizedExperiment::metadata(dds_base)$tximportInfo)
)

# crear un modelo nuevo solamente si no existe el modelo validado
cargar_o_ajustar <- function(ruta, diseno) {
  if (file.exists(ruta)) {
    modelo <- readRDS(ruta)
  } else {
    modelo <- dds_base
    DESeq2::design(modelo) <- diseno
    modelo <- DESeq2::DESeq(modelo, quiet = TRUE)
    saveRDS(modelo, ruta)
  }
  
  stopifnot(
    nrow(modelo) == 17103,
    ncol(modelo) == 31,
    identical(rownames(modelo), rownames(dds_base)),
    identical(colnames(modelo), colnames(dds_base)),
    identical(formula(DESeq2::design(modelo)), formula(diseno)),
    !is.null(DESeq2::normalizationFactors(modelo))
  )
  
  modelo
}

dds <- cargar_o_ajustar(
  file.path(outdir, "dds_fitted_original_design_n31.rds"),
  ~ recruitment_source + rnaseq_group
)

dds_ajustado <- cargar_o_ajustar(
  file.path(outdir, "dds_fitted_age_sex_adjusted_n31.rds"),
  ~ recruitment_source + age + sex + rnaseq_group
)

stopifnot(isTRUE(all.equal(
  DESeq2::normalizationFactors(dds),
  DESeq2::normalizationFactors(dds_ajustado)
)))

# 3. calcular la expresion diferencial
# utilizar alpha = 0.1 en ambos modelos para el filtrado independiente
res_control <- DESeq2::results(
  dds,
  contrast = c("rnaseq_group", "Asthma", "Control"),
  alpha = 0.1
)

res_ajustado <- DESeq2::results(
  dds_ajustado,
  contrast = c("rnaseq_group", "Asthma", "Control"),
  alpha = 0.1
)

# anotar los genes mediante ensembl
ids_ensembl <- sub("\\..*$", "", rownames(res_control))
simbolos <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = unique(ids_ensembl),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

preparar_de <- function(resultados) {
  as.data.frame(resultados) |>
    tibble::rownames_to_column("gene_id") |>
    tibble::as_tibble() |>
    dplyr::mutate(
      gene_symbol = unname(simbolos[sub("\\..*$", "", gene_id)]),
      significance = dplyr::case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 0 ~ "Up in Asthma",
        !is.na(padj) & padj < 0.05 & log2FoldChange < 0 ~ "Up in Control",
        TRUE ~ "Not significant"
      )
    ) |>
    dplyr::arrange(padj)
}

tabla_de <- preparar_de(res_control)
tabla_ajustada <- preparar_de(res_ajustado)

# comprobar los resultados previamente validados
resumen_de <- tibble(
  model = c("Original design", "Age and sex adjusted"),
  n_samples = 31L,
  tested_genes = c(nrow(tabla_de), nrow(tabla_ajustada)),
  significant_fdr05 = c(
    sum(tabla_de$padj < 0.05, na.rm = TRUE),
    sum(tabla_ajustada$padj < 0.05, na.rm = TRUE)
  ),
  significant_fdr10 = c(
    sum(tabla_de$padj < 0.10, na.rm = TRUE),
    sum(tabla_ajustada$padj < 0.10, na.rm = TRUE)
  )
)

print(resumen_de, n = Inf)

# detener la ejecucion si los resultados no coinciden con los modelos validados
stopifnot(
  resumen_de$significant_fdr05[1] == 99,
  resumen_de$significant_fdr05[2] == 63
)

# guardar resultados y genes significativos
guardar_tabla(tabla_de, "02_deseq2_asthma_vs_control_n31.csv")
guardar_tabla(tabla_ajustada, "03_deseq2_age_sex_adjusted_n31.csv")
guardar_tabla(resumen_de, "04_deseq2_model_summary_n31.csv")
guardar_tabla(tabla_de |> dplyr::filter(padj < 0.05), "05_significant_genes_fdr05_n31.csv")

# 4. generar las figuras principales de expresion diferencial
# visualizar el grafico ma
for (extension in c("png", "pdf")) {
  ruta <- file.path(figdir, paste0("01_deseq2_ma_plot_n31.", extension))
  
  if (extension == "png") {
    grDevices::png(ruta, width = 2400, height = 1800, res = 300)
  } else {
    grDevices::pdf(ruta, width = 8, height = 6)
  }
  
  DESeq2::plotMA(
    res_control,
    ylim = c(-7, 7),
    main = "Differential gene expression in asthma"
  )
  
  grDevices::dev.off()
}

# preparar el volcan con el fdr de todo el transcriptoma
datos_volcano <- tabla_de |>
  dplyr::filter(is.finite(log2FoldChange), !is.na(padj), padj > 0) |>
  dplyr::mutate(
    neglog10_fdr = -log10(padj),
    significance = factor(significance, levels = c("Not significant", "Up in Control", "Up in Asthma"))
  )

# anotar los genes con mayor evidencia estadistica
etiquetas <- datos_volcano |>
  dplyr::filter(padj < 0.05, !is.na(gene_symbol)) |>
  dplyr::slice_min(padj, n = 10, with_ties = FALSE)

p_volcano <- ggplot(datos_volcano, aes(log2FoldChange, neglog10_fdr, color = significance)) +
  geom_point(alpha = 0.65, size = 1.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey65") +
  ggrepel::geom_text_repel(
    data = etiquetas,
    aes(label = gene_symbol),
    color = "black",
    size = 3.4,
    max.overlaps = Inf,
    show.legend = FALSE,
    seed = 42
  ) +
  scale_color_manual(values = c("Not significant" = "grey75", "Up in Control" = "#C76C59", "Up in Asthma" = "#315C96")) +
  labs(
    title = "Differential gene expression in asthma",
    subtitle = "DESeq2 adjusted for recruitment cohort | 31 participants",
    x = "log2 fold change (Asthma vs Control)",
    y = "-log10(adjusted p-value)",
    color = "Expression direction",
    caption = "Significance threshold: genome-wide Benjamini-Hochberg FDR < 0.05. Positive log2 fold changes indicate higher expression in asthma."
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

print(p_volcano)
guardar_figura(p_volcano, "02_deseq2_volcano_n31", 10, 7)

# 5. evaluar la sensibilidad a las dos muestras atipicas
# definir las muestras identificadas durante el control de calidad
muestras_atipicas <- c("SRR19020907", "SRR19020966")
stopifnot(all(muestras_atipicas %in% colnames(dds_base)))

# ajustar ambos modelos con parametros identicos
# desactivar el reemplazo automatico de outliers para una comparacion controlada
dds_control_n31 <- DESeq2::DESeq(dds_base, minReplicatesForReplace = Inf, quiet = TRUE)
dds_control_n29 <- DESeq2::DESeq(dds_base[, !colnames(dds_base) %in% muestras_atipicas], minReplicatesForReplace = Inf, quiet = TRUE)

# extraer el mismo contraste y utilizar alpha = 0.1
res_control_n31 <- DESeq2::results(dds_control_n31, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)
res_control_n29 <- DESeq2::results(dds_control_n29, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)

# comparar los resultados de los modelos controlados
comparacion_sensibilidad <- tibble(
  gene_id = rownames(res_control_n31),
  log2fc_n31 = res_control_n31$log2FoldChange,
  log2fc_n29 = res_control_n29$log2FoldChange,
  lfcse_n31 = res_control_n31$lfcSE,
  lfcse_n29 = res_control_n29$lfcSE,
  padj_n31 = res_control_n31$padj,
  padj_n29 = res_control_n29$padj,
  dispersion_n31 = DESeq2::dispersions(dds_control_n31),
  dispersion_n29 = DESeq2::dispersions(dds_control_n29)
) |>
  dplyr::mutate(
    significant_n31 = !is.na(padj_n31) & padj_n31 < 0.05,
    significant_n29 = !is.na(padj_n29) & padj_n29 < 0.05,
    significant_both = significant_n31 & significant_n29,
    newly_significant = !significant_n31 & significant_n29,
    same_direction = sign(log2fc_n31) == sign(log2fc_n29),
    dispersion_ratio = dispersion_n29 / dispersion_n31,
    lfcse_ratio = lfcse_n29 / lfcse_n31
  )

# resumir la estabilidad de los genes diferencialmente expresados
resumen_sensibilidad <- tibble(
  model = c(
    "Validated primary n31",
    "Controlled n31",
    "Controlled n29",
    "Significant in both controlled models",
    "Newly significant in n29"
  ),
  significant_genes = c(
    sum(res_control$padj < 0.05, na.rm = TRUE),
    sum(comparacion_sensibilidad$significant_n31),
    sum(comparacion_sensibilidad$significant_n29),
    sum(comparacion_sensibilidad$significant_both),
    sum(comparacion_sensibilidad$newly_significant)
  )
)

print(resumen_sensibilidad, n = Inf)

# comparar dispersiones y errores estandar
resumen_dispersion <- comparacion_sensibilidad |>
  dplyr::mutate(
    category = dplyr::case_when(
      significant_both ~ "Significant in both",
      newly_significant ~ "Newly significant in n29",
      TRUE ~ "Not significant in n29"
    )
  ) |>
  dplyr::group_by(category) |>
  dplyr::summarise(
    n_genes = dplyr::n(),
    median_dispersion_n31 = median(dispersion_n31, na.rm = TRUE),
    median_dispersion_n29 = median(dispersion_n29, na.rm = TRUE),
    median_dispersion_ratio = median(dispersion_ratio, na.rm = TRUE),
    median_lfcse_ratio = median(lfcse_ratio, na.rm = TRUE),
    .groups = "drop"
  )

print(resumen_dispersion, n = Inf)

# evaluar la concordancia de los cambios de expresion
genes_comparables <- comparacion_sensibilidad |>
  dplyr::filter(is.finite(log2fc_n31), is.finite(log2fc_n29))

correlacion_lfc <- cor.test(
  genes_comparables$log2fc_n31,
  genes_comparables$log2fc_n29,
  method = "spearman",
  exact = FALSE
)

resumen_concordancia <- tibble(
  comparison = "Controlled n31 vs n29",
  n_genes = nrow(genes_comparables),
  spearman_rho = unname(correlacion_lfc$estimate),
  pvalue = correlacion_lfc$p.value
)

print(resumen_concordancia)

# verificar los resultados previamente observados
stopifnot(
  sum(comparacion_sensibilidad$significant_n31) == 96,
  sum(comparacion_sensibilidad$significant_n29) == 768,
  sum(comparacion_sensibilidad$significant_both) == 96
)

# guardar las tablas de sensibilidad
guardar_tabla(comparacion_sensibilidad, "06_deseq2_n31_n29_sensitivity.csv")
guardar_tabla(resumen_sensibilidad, "07_deseq2_sensitivity_summary.csv")
guardar_tabla(resumen_dispersion, "08_deseq2_dispersion_sensitivity.csv")
guardar_tabla(resumen_concordancia, "09_deseq2_lfc_concordance.csv")

# nota: el analisis primario conserva las 31 muestras
# la exclusion de dos muestras modifica las dispersiones y la significancia
# los resultados de n29 son exploratorios y no sustituyen el modelo principal

# 6. resumir las metricas de secuenciacion y pca
# obtener las metricas directamente de los archivos de salmon
rutas_salmon <- file.path(
  "results/pseudoalignment/salmon_quant_final",
  colnames(dds),
  "aux_info",
  "meta_info.json"
)

stopifnot(all(file.exists(rutas_salmon)))

qc_salmon <- purrr::map2_dfr(rutas_salmon, colnames(dds), function(ruta, muestra) {
  info <- jsonlite::fromJSON(ruta)
  
  tibble(
    sample = muestra,
    num_processed = as.numeric(info$num_processed),
    num_mapped = as.numeric(info$num_mapped),
    percent_mapped = as.numeric(info$percent_mapped)
  )
})

# generar una pca sobre los 500 genes mas variables
matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))
variacion <- matrixStats::rowVars(matriz_vst)
genes_variables <- order(variacion, decreasing = TRUE)[seq_len(500)]

pca <- prcomp(t(matriz_vst[genes_variables, , drop = FALSE]), center = TRUE, scale. = FALSE)
varianza_pca <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_scores <- as.data.frame(pca$x[, 1:3, drop = FALSE]) |>
  tibble::rownames_to_column("sample") |>
  tibble::as_tibble() |>
  dplyr::left_join(
    coldata |>
      tibble::rownames_to_column("sample") |>
      dplyr::select(sample, rnaseq_group, recruitment_source),
    by = "sample"
  ) |>
  dplyr::left_join(qc_salmon, by = "sample") |>
  dplyr::mutate(
    log_mapped = log10(num_mapped),
    flagged_sample = sample %in% muestras_atipicas
  )

# comprobar la asociacion entre pc3 y profundidad
cor_pc3 <- cor.test(pca_scores$PC3, pca_scores$log_mapped, method = "spearman", exact = FALSE)

resumen_pca <- tibble(
  component = paste0("PC", 1:3),
  variance_explained = round(varianza_pca[1:3], 2)
)

print(resumen_pca, n = Inf)
print(tibble(spearman_rho_pc3_depth = unname(cor_pc3$estimate), pvalue = cor_pc3$p.value))

# conservar las coordenadas y metricas para el qc final del script 8
guardar_tabla(pca_scores, "10_rnaseq_pca_and_salmon_qc_n31.csv")
guardar_tabla(resumen_pca, "11_rnaseq_pca_variance_n31.csv")

# 7. documentar la reproducibilidad del analisis
# comprobar la preservacion de las estimaciones de normalizacion
stopifnot(
  nrow(dds) == 17103,
  ncol(dds) == 31,
  !is.null(DESeq2::normalizationFactors(dds)),
  !is.null(DESeq2::normalizationFactors(dds_ajustado)),
  all(is.finite(pca_scores$log_mapped))
)

# registrar los modelos utilizados
metodos <- c(
  "Input: Salmon quantification imported by tximport",
  "Samples: 31 matched participants",
  "Prefilter: >=10 counts in at least the size of the smaller clinical group",
  "Original design: ~ recruitment_source + rnaseq_group",
  "Adjusted design: ~ recruitment_source + age + sex + rnaseq_group",
  "Primary contrast: Asthma vs Control",
  "Differential expression: DESeq2 Wald test",
  "Independent filtering: alpha = 0.1",
  "Significance: genome-wide BH FDR < 0.05",
  "Sensitivity: exclude SRR19020907 and SRR19020966",
  "PCA: 500 most variable VST-transformed genes"
)

writeLines(metodos, file.path(outdir, "12_rnaseq_analysis_methods.txt"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "13_session_info.txt"))