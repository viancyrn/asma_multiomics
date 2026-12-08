# 1. preparar el entorno y cargar las muestras de rnaseq
library(tidyverse)
library(DESeq2)
library(tximport)
library(jsonlite)
library(pheatmap)
library(matrixStats)
library(ggrepel)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/gene_expression"
qcdir <- "results/quality_control"
figdir <- file.path(qcdir, "figures")
tabdir <- file.path(qcdir, "tables")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

# cargar cuantificaciones y alinear metadatos por srr
txi <- readRDS(file.path(outdir, "tximport_gene_counts_n31.rds"))
manifest <- read.csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", stringsAsFactors = FALSE)

stopifnot(
  nrow(manifest) == 31,
  !anyDuplicated(manifest$srr),
  setequal(colnames(txi$counts), manifest$srr)
)

coldata <- manifest[match(colnames(txi$counts), manifest$srr), , drop = FALSE]
rownames(coldata) <- coldata$srr
coldata$rnaseq_group <- factor(coldata$rnaseq_group, levels = c("Control", "Asthma"))
coldata$recruitment_source <- factor(coldata$recruitment_source)

stopifnot(identical(rownames(coldata), colnames(txi$counts)))

muestras_atipicas <- c("SRR19020907", "SRR19020966")

# 2. construir los conteos para qc con el mismo prefiltrado de deseq2
dds_qc <- DESeq2::DESeqDataSetFromTximport(
  txi,
  colData = coldata,
  design = ~ recruitment_source + rnaseq_group
)

min_samples <- min(table(coldata$rnaseq_group))
dds_qc <- dds_qc[rowSums(DESeq2::counts(dds_qc) >= 10) >= min_samples, ]

stopifnot(nrow(dds_qc) == 17103, ncol(dds_qc) == 31)

dds_qc <- DESeq2::estimateSizeFactors(dds_qc)

matriz_vst <- SummarizedExperiment::assay(
  DESeq2::varianceStabilizingTransformation(dds_qc, blind = TRUE)
)

conteos_norm <- DESeq2::counts(dds_qc, normalized = TRUE)

# 3. evaluar las correlaciones spearman entre muestras
matriz_cor <- stats::cor(matriz_vst, method = "spearman")

stopifnot(
  identical(rownames(matriz_cor), colnames(dds_qc)),
  all(is.finite(matriz_cor))
)

anotacion_qc <- as.data.frame(
  coldata[, c("rnaseq_group", "recruitment_source"), drop = FALSE]
)

pheatmap::pheatmap(
  matriz_cor,
  annotation_row = anotacion_qc,
  annotation_col = anotacion_qc,
  clustering_distance_rows = as.dist(1 - matriz_cor),
  clustering_distance_cols = as.dist(1 - matriz_cor),
  main = "Spearman correlations between RNA-seq samples (n = 31)",
  fontsize_row = 6,
  fontsize_col = 6,
  border_color = NA,
  filename = file.path(figdir, "01_rnaseq_sample_correlation_n31.png"),
  width = 11,
  height = 10
)

cor_sin_diag <- matriz_cor
diag(cor_sin_diag) <- NA_real_

resumen_cor <- tibble(
  sample = colnames(matriz_cor),
  median_spearman = apply(cor_sin_diag, 2, median, na.rm = TRUE),
  minimum_spearman = apply(cor_sin_diag, 2, min, na.rm = TRUE)
) |>
  dplyr::left_join(
    coldata |>
      tibble::rownames_to_column("sample") |>
      dplyr::select(sample, rnaseq_group, recruitment_source),
    by = "sample"
  ) |>
  dplyr::arrange(median_spearman)

print(resumen_cor, n = Inf)

write.csv(
  matriz_cor,
  file.path(tabdir, "01_rnaseq_sample_correlation_n31.csv")
)

readr::write_csv(
  resumen_cor,
  file.path(tabdir, "02_rnaseq_correlation_summary_n31.csv")
)

# 4. comparar distribuciones de expresion entre muestras
# omitir solo los puntos extremos del grafico, no los genes del calculo
datos_boxplot <- as.data.frame(log2(conteos_norm + 1)) |>
  tibble::rownames_to_column("gene_id") |>
  tidyr::pivot_longer(
    -gene_id,
    names_to = "sample",
    values_to = "expression"
  ) |>
  dplyr::mutate(
    sample = factor(sample, levels = colnames(dds_qc))
  )

# definir el estilo comun de las figuras
tema_figuras <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 15, face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 6)),
  plot.subtitle = ggplot2::element_text(size = 12, hjust = 0.5, margin = ggplot2::margin(b = 10)),
  plot.caption = ggplot2::element_text(size = 10, hjust = 0.5, colour = "#536575", margin = ggplot2::margin(t = 10)),
  plot.title.position = "plot",
  plot.caption.position = "plot",
  plot.margin = ggplot2::margin(12, 12, 12, 12)
)

p_boxplot <- ggplot2::ggplot(
  datos_boxplot,
  ggplot2::aes(sample, expression)
) +
  ggplot2::geom_boxplot(
    fill = "#B8C9D9",
    width = 0.7,
    outlier.shape = NA
  ) +
  ggplot2::labs(
    title = "Distribution of normalized RNA-seq counts (n = 31)",
    x = "RNA-seq sample",
    y = "log2(normalized counts + 1)"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)
  )

p_boxplot <- p_boxplot + tema_figuras

print(p_boxplot)

ggplot2::ggsave(
  file.path(figdir, "02_rnaseq_normalized_counts_boxplots_n31.png"),
  p_boxplot,
  width = 13,
  height = 6,
  dpi = 300
)

# 5. resumir las metricas salmon y la pca
rutas_salmon <- file.path(
  "results/pseudoalignment/salmon_quant_final",
  colnames(dds_qc),
  "aux_info",
  "meta_info.json"
)

stopifnot(all(file.exists(rutas_salmon)))

qc_salmon <- purrr::map2_dfr(
  rutas_salmon,
  colnames(dds_qc),
  function(ruta, muestra) {
    info <- jsonlite::fromJSON(ruta)
    tibble(
      sample = muestra,
      num_processed = as.numeric(info$num_processed),
      num_mapped = as.numeric(info$num_mapped),
      percent_mapped = as.numeric(info$percent_mapped)
    )
  }
)

variacion <- matrixStats::rowVars(matriz_vst)
genes_variables <- order(variacion, decreasing = TRUE)[seq_len(500)]

pca <- stats::prcomp(
  t(matriz_vst[genes_variables, , drop = FALSE]),
  center = TRUE,
  scale. = FALSE
)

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

cor_pc3 <- stats::cor.test(
  pca_scores$PC3,
  pca_scores$log_mapped,
  method = "spearman",
  exact = FALSE
)

resumen_pca <- tibble(
  component = paste0("PC", 1:3),
  variance_explained = round(varianza_pca[1:3], 2)
)

print(resumen_pca, n = Inf)

print(
  tibble(
    spearman_rho_pc3_depth = unname(cor_pc3$estimate),
    pvalue = cor_pc3$p.value
  )
)

# conservar las rutas originales utilizadas en los analisis posteriores
write.csv(
  pca_scores,
  file.path(outdir, "10_rnaseq_pca_and_salmon_qc_n31.csv"),
  row.names = FALSE
)

write.csv(
  resumen_pca,
  file.path(outdir, "11_rnaseq_pca_variance_n31.csv"),
  row.names = FALSE
)

# 6. identificar señales atipicas sin excluir muestras automaticamente
resumen_qc <- resumen_cor |>
  dplyr::left_join(qc_salmon, by = "sample") |>
  dplyr::left_join(
    pca_scores |>
      dplyr::select(sample, PC1, PC2, PC3, log_mapped),
    by = "sample"
  ) |>
  dplyr::mutate(
    flagged_previously = sample %in% muestras_atipicas
  )

stopifnot(
  nrow(resumen_qc) == 31,
  all(is.finite(resumen_qc$log_mapped))
)

print(resumen_qc, n = Inf)

readr::write_csv(
  resumen_qc,
  file.path(tabdir, "03_rnaseq_sample_qc_summary_n31.csv")
)

# visualizar la pca y resaltar las muestras previamente señaladas
p_pca <- ggplot2::ggplot(
  pca_scores,
  ggplot2::aes(
    PC1, PC2,
    color = rnaseq_group,
    shape = recruitment_source
  )
) +
  ggplot2::geom_point(size = 3) +
  ggrepel::geom_text_repel(
    data = pca_scores |>
      dplyr::filter(flagged_sample),
    ggplot2::aes(label = sample),
    show.legend = FALSE,
    max.overlaps = Inf
  ) +
  ggplot2::labs(
    title = "RNA-seq sample PCA (n = 31)",
    x = sprintf("PC1 (%.1f%%)", varianza_pca[1]),
    y = sprintf("PC2 (%.1f%%)", varianza_pca[2]),
    color = "Group",
    shape = "Recruitment cohort"
  ) +
  ggplot2::theme_classic(base_size = 12)

p_pca <- p_pca + tema_figuras

print(p_pca)

ggplot2::ggsave(
  file.path(figdir, "03_rnaseq_pca_n31.png"),
  p_pca,
  width = 9,
  height = 6,
  dpi = 300
)

stopifnot(
  nrow(resumen_qc) == 31,
  all(is.finite(resumen_qc$log_mapped))
)

# 7. definir la cohorte de rnaseq tras el control de calidad
# aplicar el umbral de correlacion mediana acordado
umbral_cor <- 0.90

decision_qc <- resumen_qc |>
  dplyr::mutate(
    qc_decision = dplyr::if_else(
      median_spearman < umbral_cor,
      "Exclude",
      "Retain"
    )
  ) |>
  dplyr::arrange(median_spearman)

print(
  decision_qc |>
    dplyr::select(sample, rnaseq_group, median_spearman, qc_decision),
  n = Inf
)

# identificar muestras excluidas y conservar las restantes
muestras_excluidas <- decision_qc |>
  dplyr::filter(qc_decision == "Exclude") |>
  dplyr::pull(sample)

muestras_finales <- colnames(dds_qc)[
  !colnames(dds_qc) %in% muestras_excluidas
]

stopifnot(
  setequal(muestras_excluidas, c("SRR19020966", "SRR19020907")),
  length(muestras_finales) == 29
)

print(table(coldata[muestras_finales, "rnaseq_group"]))

# guardar la decision de qc y el manifiesto filtrado
readr::write_csv(
  decision_qc,
  file.path(tabdir, "04_rnaseq_qc_exclusion_decisions_n31.csv")
)

manifest_n29 <- manifest |>
  dplyr::filter(srr %in% muestras_finales)

stopifnot(nrow(manifest_n29) == 29)

readr::write_csv(
  manifest_n29,
  "data/metadata/multiomics_sample_manifest_n29_qc.csv"
)

# 8. preparar los datos definitivos para deseq2
# cargar los metadatos clinicos
rutas_clinicas <- c(
  "data/metadata/selected_samples_n31.rds",
  "results/data:csv_files/selected_samples_n31.rds",
  "results/selected_samples_n31.rds"
)

ruta_clinica <- rutas_clinicas[file.exists(rutas_clinicas)][1]
stopifnot(!is.na(ruta_clinica))
selected_samples <- readRDS(ruta_clinica)

stopifnot(all(c("geo_id", "bal_eo") %in% colnames(selected_samples)), !anyDuplicated(selected_samples$geo_id))

# incorporar los eosinofilos en bal al manifiesto definitivo
manifest_n29 <- manifest_n29 |> dplyr::select(-dplyr::any_of(c("bal_eo", "bal_eos_pct"))) |>
  dplyr::left_join(selected_samples |> dplyr::select(geo_id, bal_eo), by = "geo_id", relationship = "one-to-one") |>
  dplyr::mutate(bal_eos_pct = as.numeric(bal_eo) * 100)

# ordenar el manifiesto segun las cuantificaciones
manifest_n29 <- manifest_n29[match(muestras_finales, manifest_n29$srr), ]

# seleccionar las cuantificaciones de las 29 muestras
txi_n29 <- txi
for (campo in c("abundance", "counts", "length")) {txi_n29[[campo]] <- txi[[campo]][, manifest_n29$srr, drop = FALSE]}

# verificar la integridad de los datos definitivos
stopifnot(nrow(manifest_n29) == 29, ncol(txi_n29$counts) == 29, !anyDuplicated(manifest_n29$srr), !anyDuplicated(manifest_n29$geo_id), !anyNA(manifest_n29[, c("rnaseq_group", "recruitment_source", "age", "sex", "bal_eos_pct")]), all(is.finite(manifest_n29$bal_eos_pct)), all(manifest_n29$bal_eos_pct >= 0 & manifest_n29$bal_eos_pct <= 100), identical(manifest_n29$srr, colnames(txi_n29$counts)), identical(colnames(txi_n29$counts), colnames(txi_n29$abundance)), identical(colnames(txi_n29$counts), colnames(txi_n29$length)))

table(manifest_n29$rnaseq_group)
summary(manifest_n29$bal_eos_pct)
dim(txi_n29$counts)

# guardar los datos definitivos para el analisis de expresion diferencial
readr::write_csv(manifest_n29, "data/metadata/multiomics_sample_manifest_n29_qc.csv")
saveRDS(txi_n29, file.path(outdir, "tximport_gene_counts_n29.rds"))


# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, ancho = 12, alto = NULL, titulo = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}


# 9. exportar las tablas resumen del control de calidad
guardar_tabla_jpg(resumen_pca, "04_rnaseq_pca_variance_n31", ancho = 9, titulo = "RNA-seq principal component variance")

tabla_decisiones <- decision_qc |> dplyr::filter(qc_decision == "Exclude") |> dplyr::transmute(Sample = sample, Group = rnaseq_group, `Median Spearman rho` = round(median_spearman, 4), Decision = qc_decision)

guardar_tabla_jpg(tabla_decisiones, "05_rnaseq_qc_exclusion_decisions_n31", ancho = 12, titulo = "RNA-seq sample exclusion decisions", nota = "Samples with median Spearman correlation below 0.90 were excluded.")

tabla_cohorte_qc <- dplyr::bind_rows(manifest |> dplyr::count(rnaseq_group, name = "Participants") |> dplyr::mutate(Cohort = "Before RNA-seq QC"), manifest_n29 |> dplyr::count(rnaseq_group, name = "Participants") |> dplyr::mutate(Cohort = "After RNA-seq QC")) |> dplyr::rename(Group = rnaseq_group) |> tidyr::pivot_wider(names_from = Group, values_from = Participants, values_fill = 0) |> dplyr::mutate(Total = Control + Asthma)

readr::write_csv(tabla_cohorte_qc, file.path(tabdir, "05_cohort_composition_before_after_qc.csv"))

guardar_tabla_jpg(tabla_cohorte_qc, "06_cohort_composition_before_after_qc", ancho = 11, titulo = "Final cohort selection after RNA-seq quality control")
