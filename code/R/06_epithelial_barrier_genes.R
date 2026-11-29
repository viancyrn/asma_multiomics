# 1. preparar el entorno y los resultados de rnaseq
library(tidyverse)
library(DESeq2)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(pheatmap)

setwd("/Volumes/BACKUPS/asma_multiomics")

tabdir <- "results/epithelial_barrier/tables"
figdir <- "results/epithelial_barrier/figures"
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

colores <- c(Control = "#C76C59", Asthma = "#315C96")
guardar_tabla <- function(x, nombre) write.csv(x, file.path(tabdir, nombre), row.names = FALSE)

# cargar los modelos definitivos conservando la normalizacion de salmon
dds <- readRDS("results/gene_expression/dds_fitted_original_design_n31.rds")
dds_ajustado <- readRDS("results/gene_expression/dds_fitted_age_sex_adjusted_n31.rds")

stopifnot(ncol(dds) == 31, identical(colnames(dds), colnames(dds_ajustado)))

# conservar alpha = 0.1 para reproducir el filtrado independiente original
res_control <- DESeq2::results(dds, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)
res_ajustado <- DESeq2::results(dds_ajustado, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)

tabla_de_control <- as.data.frame(res_control) |> tibble::rownames_to_column("gene_id") |> tibble::as_tibble()
tabla_de_ajustado <- as.data.frame(res_ajustado) |> tibble::rownames_to_column("gene_id") |> tibble::as_tibble()

# obtener la expresion transformada para anotacion y visualizacion
matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))

ids_ensembl <- sub("\\..*$", "", rownames(matriz_vst))
simbolos <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ids_ensembl), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

anotacion_rnaseq <- tibble(
  gene_id = rownames(matriz_vst),
  gene_symbol = unname(simbolos[ids_ensembl]),
  mean_vst = rowMeans(matriz_vst)
)

# seleccionar una entrada por gen y conservar el identificador revisado de tjp1
representantes <- anotacion_rnaseq |>
  dplyr::filter(!is.na(gene_symbol)) |>
  dplyr::filter(gene_symbol != "TJP1" | gene_id == "ENSG00000104067") |>
  dplyr::group_by(gene_symbol) |>
  dplyr::slice_max(mean_vst, n = 1, with_ties = FALSE) |>
  dplyr::ungroup()

# 2. definir los genes epiteliales y los niveles de analisis
# panel estructural: adhesion, uniones estrechas y diferenciacion
panel_barrera <- tibble::tribble(
  ~gene_symbol, ~category,
  "TJP1", "Tight junction",
  "TJP2", "Tight junction",
  "OCLN", "Tight junction",
  "CLDN1", "Tight junction",
  "CLDN4", "Tight junction",
  "CLDN18", "Tight junction",
  "CDH1", "Cell adhesion",
  "CDH26", "Cell adhesion",
  "EPCAM", "Cell adhesion",
  "DSG2", "Cell adhesion",
  "DSC2", "Cell adhesion",
  "JUP", "Cell adhesion",
  "KRT5", "Epithelial differentiation",
  "KRT8", "Epithelial differentiation",
  "KRT18", "Epithelial differentiation",
  "KRT19", "Epithelial differentiation",
  "SCEL", "Epithelial differentiation",
  "MUC5AC", "Mucus regulation",
  "MUC5B", "Mucus regulation",
  "MUC1", "Mucus regulation",
  "CLCA1", "Mucus regulation",
  "B3GNT6", "Mucus regulation",
  "BPIFA1", "Innate defense",
  "BPIFB1", "Innate defense",
  "SLPI", "Innate defense",
  "SCGB1A1", "Innate defense",
  "CST1", "Epithelial secretory response",
  "NOS2", "Epithelial inflammation"
) |>
  dplyr::mutate(
    analysis_group = if_else(
      category %in% c("Tight junction", "Cell adhesion", "Epithelial differentiation"),
      "Structural epithelial barrier",
      "Exploratory epithelial response"
    )
  )

stopifnot(nrow(panel_barrera) == 28, sum(panel_barrera$analysis_group == "Structural epithelial barrier") == 17, !anyDuplicated(panel_barrera$gene_symbol))

# nota: documentar la seleccion bibliografica del panel y la reclasificacion posterior de cdh26

# 3. evaluar la expresion diferencial y su sensibilidad

# integrar identificadores y resultados de ambos modelos
resultados_panel <- panel_barrera |>
  dplyr::left_join(representantes |> dplyr::select(gene_symbol, gene_id), by = "gene_symbol") |>
  dplyr::left_join(tabla_de_control |> dplyr::select(gene_id, baseMean, log2FoldChange, lfcSE, pvalue, padj), by = "gene_id") |>
  dplyr::left_join(tabla_de_ajustado |> dplyr::select(gene_id, lfc_adjusted = log2FoldChange, padj_adjusted = padj), by = "gene_id") |>
  dplyr::mutate(
    tested = !is.na(pvalue),
    ci_low = log2FoldChange - stats::qnorm(0.975) * lfcSE,
    ci_high = log2FoldChange + stats::qnorm(0.975) * lfcSE,
    significance = dplyr::case_when(
      !is.na(padj) & padj < 0.05 ~ "Genome-wide FDR < 0.05",
      TRUE ~ "Not significant"
    ),
    robust_fdr05 = !is.na(padj) & padj < 0.05 & !is.na(padj_adjusted) & padj_adjusted < 0.05
  ) |>
  dplyr::arrange(analysis_group, category, padj)

# resumir los resultados por grupo biologico
resumen_panel <- resultados_panel |>
  dplyr::group_by(analysis_group) |>
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_tested = sum(tested),
    significant_fdr05 = sum(padj < 0.05, na.rm = TRUE),
    significant_adjusted_fdr05 = sum(padj_adjusted < 0.05, na.rm = TRUE),
    significant_both_models = sum(robust_fdr05),
    .groups = "drop"
  )

print(resumen_panel, n = Inf)
print(resultados_panel |> dplyr::filter(padj < 0.05) |> dplyr::select(gene_symbol, category, log2FoldChange, padj, lfc_adjusted, padj_adjusted), n = Inf)

guardar_tabla(resultados_panel, "01_epithelial_gene_expression_n31.csv")
guardar_tabla(resumen_panel, "02_epithelial_analysis_summary.csv")

# nota: la correccion fdr procede del analisis global de 17103 genes
# los genes exploratorios no constituyen una prueba independiente del descubrimiento

# 4. visualizar la expresion de la respuesta epitelial exploratoria
# mantener la figura estructural de 17 genes en el script 8
datos_figura <- resultados_panel |>
  dplyr::filter(analysis_group == "Exploratory epithelial response", tested) |>
  dplyr::mutate(gene_symbol = forcats::fct_reorder(gene_symbol, log2FoldChange))

p_exploratorio <- ggplot(datos_figura, aes(log2FoldChange, gene_symbol, color = significance)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.18, linewidth = 0.6) +
  geom_point(size = 2.8) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("Genome-wide FDR < 0.05" = "#315C96", "Not significant" = "grey65")) +
  labs(
    title = "Exploratory epithelial gene expression in asthma",
    subtitle = "DESeq2 adjusted for recruitment cohort | 31 participants",
    x = "log2 fold change (Asthma vs Control)",
    y = NULL,
    color = "Statistical significance",
    caption = "Points show estimated log2 fold changes; lines indicate unadjusted 95% Wald confidence intervals. Positive values indicate higher expression in asthma. Gene selection is exploratory."
  ) +
  theme_classic(base_size = 11) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "bottom")

print(p_exploratorio)
ggplot2::ggsave(file.path(figdir, "01_exploratory_epithelial_de_n31.png"), p_exploratorio, width = 11, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(figdir, "01_exploratory_epithelial_de_n31.pdf"), p_exploratorio, width = 11, height = 8, bg = "white")

# 5. visualizar la expresion de los genes significativos

# seleccionar genes con fdr global inferior a 0.05
genes_heatmap <- resultados_panel |>
  dplyr::filter(!is.na(padj), padj < 0.05, !is.na(gene_id))

if (nrow(genes_heatmap) > 0) {
  
  # transformar la expresion a z-scores por gen
  matriz_heatmap <- matriz_vst[genes_heatmap$gene_id, , drop = FALSE]
  rownames(matriz_heatmap) <- genes_heatmap$gene_symbol
  matriz_heatmap <- t(scale(t(matriz_heatmap)))
  
  # ordenar las muestras por grupo clinico y cohorte
  metadata <- as.data.frame(SummarizedExperiment::colData(dds)) |>
    tibble::rownames_to_column("sample") |>
    dplyr::mutate(
      rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")),
      recruitment_source = factor(recruitment_source)
    )
  
  metadata <- metadata[match(colnames(matriz_heatmap), metadata$sample), , drop = FALSE]
  orden <- order(metadata$rnaseq_group, metadata$recruitment_source)
  
  matriz_heatmap <- matriz_heatmap[, orden, drop = FALSE]
  metadata <- metadata[orden, , drop = FALSE]
  
  anotacion_muestras <- data.frame(
    "Clinical group" = metadata$rnaseq_group,
    "Recruitment cohort" = metadata$recruitment_source,
    check.names = FALSE,
    row.names = metadata$sample
  )
  
  grupos <- interaction(metadata$rnaseq_group, metadata$recruitment_source, drop = TRUE)
  separaciones <- which(as.character(head(grupos, -1)) != as.character(tail(grupos, -1)))
  
  # definir una escala simetrica de expresion estandarizada
  limite_z <- max(abs(matriz_heatmap))
  escala <- seq(-limite_z, limite_z, length.out = 101)
  colores_heatmap <- grDevices::colorRampPalette(c("#4575B4", "white", "#C76C59"))(100)
  
  # utilizar un solo mapa de calor definitivo
  for (extension in c("png", "pdf")) {
    pheatmap::pheatmap(
      matriz_heatmap,
      cluster_rows = nrow(matriz_heatmap) > 1,
      cluster_cols = FALSE,
      annotation_col = anotacion_muestras,
      gaps_col = separaciones,
      color = colores_heatmap,
      breaks = escala,
      show_colnames = FALSE,
      border_color = NA,
      fontsize_row = 11,
      main = "Expression of differentially expressed epithelial genes",
      filename = file.path(figdir, paste0("02_epithelial_gene_expression_heatmap_n31.", extension)),
      width = 11,
      height = 5.5
    )
  }
}

# nota: los colores del heatmap indican z-scores calculados por gen
# no representan fold changes ni concentraciones absolutas de arn