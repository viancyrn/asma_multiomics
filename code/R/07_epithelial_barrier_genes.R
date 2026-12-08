# 1. preparar el entorno y cargar los resultados definitivos
library(tidyverse)
library(DESeq2)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/gene_expression"
tabdir <- "results/epithelial_barrier/tables"
figdir <- "results/epithelial_barrier/figures"

dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# definir los colores y las funciones de exportacion
colores <- c(Control = "#C76C59", Asthma = "#315C96")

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

# cargar los metadatos y el modelo principal
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE)
dds <- readRDS(file.path(outdir, "dds_fitted_primary_n29.rds"))

# cargar los resultados anotados de los tres modelos
tabla_base <- readr::read_csv(file.path(outdir, "06_deseq2_primary_n29.csv"), show_col_types = FALSE)
tabla_bal <- readr::read_csv(file.path(outdir, "07_deseq2_bal_adjusted_n29.csv"), show_col_types = FALSE)
tabla_edad_sexo <- readr::read_csv(file.path(outdir, "08_deseq2_age_sex_adjusted_n29.csv"), show_col_types = FALSE)
comparacion_modelos <- readr::read_csv(file.path(outdir, "24_deseq2_three_model_comparison_n29.csv"), show_col_types = FALSE)
genes_persistentes <- readr::read_csv(file.path(outdir, "26_significant_genes_all_models_n29.csv"), show_col_types = FALSE)

# verificar la correspondencia de las muestras y los genes
stopifnot(nrow(manifest) == 29, ncol(dds) == 29, identical(manifest$srr, colnames(dds)))
stopifnot(setequal(rownames(dds), tabla_base$gene_id), setequal(tabla_base$gene_id, tabla_bal$gene_id), setequal(tabla_base$gene_id, tabla_edad_sexo$gene_id))
stopifnot(nrow(comparacion_modelos) == nrow(dds), !anyDuplicated(comparacion_modelos$gene_id))
stopifnot(!any(manifest$srr %in% c("SRR19020907", "SRR19020966")))

# obtener la expresion transformada y los conteos normalizados
matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))
conteos_norm <- DESeq2::counts(dds, normalized = TRUE)

# preparar la anotacion de los genes
anotacion_rnaseq <- tabla_base |>
  dplyr::select(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id) |>
  dplyr::mutate(mean_vst = rowMeans(matriz_vst)[gene_id])

# seleccionar una entrada representativa por simbolo
representantes <- anotacion_rnaseq |>
  dplyr::filter(!is.na(gene_symbol)) |>
  dplyr::filter(gene_symbol != "TJP1" | ensembl_id == "ENSG00000104067") |>
  dplyr::group_by(gene_symbol) |>
  dplyr::slice_max(mean_vst, n = 1, with_ties = FALSE) |>
  dplyr::ungroup()

# verificar los datos para el analisis funcional
dim(matriz_vst)
dim(conteos_norm)
table(manifest$rnaseq_group)

print(genes_persistentes |> dplyr::select(gene_symbol, log2fc_base, padj_base, log2fc_bal, padj_bal, log2fc_edad_sexo, padj_edad_sexo), width = Inf)

# 2. definir los genes epiteliales y los niveles de analisis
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
  dplyr::mutate(analysis_group = if_else(category %in% c("Tight junction", "Cell adhesion", "Epithelial differentiation"), "Structural epithelial barrier", "Exploratory epithelial response"))

# verificar la composicion y cobertura del panel
stopifnot(nrow(panel_barrera) == 28, sum(panel_barrera$analysis_group == "Structural epithelial barrier") == 17, !anyDuplicated(panel_barrera$gene_symbol))

cobertura_panel <- panel_barrera |>
  dplyr::left_join(representantes |> dplyr::select(gene_symbol, gene_id, ensembl_id, gene_name, entrez_id), by = "gene_symbol", relationship = "one-to-one") |>
  dplyr::mutate(available = !is.na(gene_id))

print(cobertura_panel, n = Inf, width = Inf)
cobertura_panel |> dplyr::count(analysis_group, available)
guardar_tabla(cobertura_panel, "01_epithelial_gene_panel_coverage_n29.csv")

# 3. evaluar la expresion diferencial en los tres modelos
resultados_modelos <- list("Primary model" = tabla_base, "BAL-adjusted model" = tabla_bal, "Age/sex-adjusted model" = tabla_edad_sexo)

# integrar los resultados de expresion diferencial
resultados_panel <- purrr::imap_dfr(resultados_modelos, function(datos, nombre) {
  cobertura_panel |>
    dplyr::left_join(datos |> dplyr::select(gene_id, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj), by = "gene_id", relationship = "one-to-one") |>
    dplyr::mutate(model = nombre, tested = !is.na(pvalue), ci_low = log2FoldChange - stats::qnorm(0.975) * lfcSE, ci_high = log2FoldChange + stats::qnorm(0.975) * lfcSE, significance = dplyr::case_when(
      !available ~ "Not available",
      is.na(padj) ~ "FDR unavailable",
      padj < 0.05 & log2FoldChange > 0 ~ "Up in Asthma",
      padj < 0.05 & log2FoldChange < 0 ~ "Down in Asthma",
      TRUE ~ "Not significant"))
}) |>
  dplyr::mutate(model = factor(model, levels = names(resultados_modelos))) |>
  dplyr::arrange(model, analysis_group, category, padj)

stopifnot(nrow(resultados_panel) == 28 * 3)

# resumir la expresion diferencial por modelo y grupo biologico
resumen_panel <- resultados_panel |>
  dplyr::group_by(model, analysis_group) |>
  dplyr::summarise(n_genes = dplyr::n(), n_available = sum(available), n_tested = sum(tested), n_with_fdr = sum(!is.na(padj)), significant_fdr05 = sum(padj < 0.05, na.rm = TRUE), upregulated = sum(significance == "Up in Asthma"), downregulated = sum(significance == "Down in Asthma"), .groups = "drop")

print(resumen_panel, n = Inf, width = Inf)

# identificar los genes epiteliales significativos
genes_panel_significativos <- resultados_panel |>
  dplyr::filter(padj < 0.05) |>
  dplyr::select(model, gene_symbol, category, analysis_group, log2FoldChange, lfcSE, padj, significance) |>
  dplyr::arrange(model, padj)

print(genes_panel_significativos, n = Inf, width = Inf)

# comparar los efectos de expresion entre los tres modelos
comparacion_panel <- resultados_panel |>
  dplyr::select(gene_symbol, gene_id, category, analysis_group, model, log2FoldChange, lfcSE, pvalue, padj, significance) |>
  dplyr::mutate(model = dplyr::recode(as.character(model), "Primary model" = "primary", "BAL-adjusted model" = "bal", "Age/sex-adjusted model" = "age_sex")) |>
  tidyr::pivot_wider(names_from = model, values_from = c(log2FoldChange, lfcSE, pvalue, padj, significance)) |>
  dplyr::mutate(significant_all = !is.na(padj_primary) & padj_primary < 0.05 & !is.na(padj_bal) & padj_bal < 0.05 & !is.na(padj_age_sex) & padj_age_sex < 0.05, same_direction = sign(log2FoldChange_primary) == sign(log2FoldChange_bal) & sign(log2FoldChange_primary) == sign(log2FoldChange_age_sex)) |>
  dplyr::arrange(analysis_group, category, padj_primary)

print(comparacion_panel |> dplyr::select(gene_symbol, log2FoldChange_primary, padj_primary, log2FoldChange_bal, padj_bal, log2FoldChange_age_sex, padj_age_sex), n = Inf, width = Inf)

# guardar los resultados
guardar_tabla(resultados_panel, "02_epithelial_gene_expression_n29.csv")
guardar_tabla(resumen_panel, "03_epithelial_analysis_summary_n29.csv")
guardar_tabla(genes_panel_significativos, "04_significant_epithelial_genes_n29.csv")
guardar_tabla(comparacion_panel, "05_epithelial_three_model_comparison_n29.csv")

# 4. visualizar los genes de la barrera epitelial
colores_modelos <- c("Primary model" = "#315C96", "BAL-adjusted model" = "#67A58B", "Age/sex-adjusted model" = "#9870B0")

# definir una funcion para visualizar los efectos de expresion
crear_forest <- function(datos, titulo) {
  datos_plot <- datos |>
    dplyr::filter(tested, is.finite(log2FoldChange), is.finite(lfcSE)) |>
    dplyr::mutate(gene_symbol = factor(gene_symbol, levels = rev(unique(datos$gene_symbol))), evidence = if_else(!is.na(padj) & padj < 0.05, "FDR < 0.05", "Not significant"))
  
  posicion <- ggplot2::position_dodge(width = 0.65)
  
  ggplot(datos_plot, aes(log2FoldChange, gene_symbol, color = model, group = model)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15, linewidth = 0.6, position = posicion) +
    geom_point(aes(shape = evidence), size = 2.8, position = posicion) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y") +
    scale_color_manual(values = colores_modelos) +
    scale_shape_manual(values = c("FDR < 0.05" = 16, "Not significant" = 1)) +
    labs(title = titulo, subtitle = "Three DESeq2 models | Asthma vs Control | n = 29", x = "log2 fold change (Asthma vs Control)", y = NULL, color = "Statistical model", shape = "Genome-wide significance", caption = "Points represent estimated log2 fold changes; lines indicate unadjusted 95% Wald confidence intervals.") +
    theme_classic(base_size = 12) +
    theme(strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "bottom", legend.box = "vertical", plot.title = element_text(face = "bold"))
}

# seleccionar los genes estructurales
datos_estructurales <- resultados_panel |>
  dplyr::filter(analysis_group == "Structural epithelial barrier")

p_estructural <- crear_forest(datos_estructurales, "Structural epithelial barrier gene expression in asthma")
print(p_estructural)
guardar_figura(p_estructural, "01_structural_barrier_forest_n29", 13, 11)

# 5. visualizar la respuesta epitelial exploratoria
datos_exploratorios <- resultados_panel |>
  dplyr::filter(analysis_group == "Exploratory epithelial response")

p_exploratorio <- crear_forest(datos_exploratorios, "Exploratory epithelial gene expression in asthma")
print(p_exploratorio)
guardar_figura(p_exploratorio, "02_exploratory_epithelial_forest_n29", 13, 9)

# 6. evaluar la equivalencia exploratoria del panel estructural
# definir el margen de equivalencia en log2 fold change
margen_equivalencia <- 0.5

# calcular los intervalos de confianza del 90% y las pruebas tost
equivalencia_panel <- resultados_panel |>
  dplyr::filter(analysis_group == "Structural epithelial barrier") |>
  dplyr::mutate(
    ci90_low = log2FoldChange - stats::qnorm(0.95) * lfcSE,
    ci90_high = log2FoldChange + stats::qnorm(0.95) * lfcSE,
    p_lower = stats::pnorm((log2FoldChange + margen_equivalencia) / lfcSE, lower.tail = FALSE),
    p_upper = stats::pnorm((log2FoldChange - margen_equivalencia) / lfcSE),
    p_equivalence = if_else(tested & is.finite(lfcSE) & lfcSE > 0, pmax(p_lower, p_upper), NA_real_),
    equivalent_nominal = !is.na(p_equivalence) & p_equivalence < 0.05
  ) |>
  dplyr::group_by(model) |>
  dplyr::mutate(padj_equivalence = p.adjust(p_equivalence, method = "BH"), equivalent_fdr05 = !is.na(padj_equivalence) & padj_equivalence < 0.05) |>
  dplyr::ungroup() |>
  dplyr::mutate(equivalence_status = dplyr::case_when(
    equivalent_fdr05 ~ "Equivalent (panel FDR < 0.05)",
    equivalent_nominal ~ "Equivalent (nominal p < 0.05)",
    is.na(p_equivalence) ~ "Not tested",
    TRUE ~ "Equivalence not established"
  )) |>
  dplyr::arrange(model, category, gene_symbol)

stopifnot(nrow(equivalencia_panel) == 17 * 3)

# resumir la equivalencia por modelo
resumen_equivalencia <- equivalencia_panel |>
  dplyr::group_by(model) |>
  dplyr::summarise(n_genes = dplyr::n(), n_tested = sum(!is.na(p_equivalence)), equivalent_nominal = sum(equivalent_nominal), equivalent_fdr05 = sum(equivalent_fdr05), .groups = "drop")

# resumir la equivalencia por categoria biologica
resumen_equivalencia_categoria <- equivalencia_panel |>
  dplyr::group_by(model, category) |>
  dplyr::summarise(n_genes = dplyr::n(), equivalent_nominal = sum(equivalent_nominal), equivalent_fdr05 = sum(equivalent_fdr05), .groups = "drop")

print(resumen_equivalencia, n = Inf, width = Inf)
print(resumen_equivalencia_categoria, n = Inf, width = Inf)

print(equivalencia_panel |>
        dplyr::filter(model == "Primary model") |>
        dplyr::select(gene_symbol, log2FoldChange, ci90_low, ci90_high, p_equivalence, padj_equivalence, equivalence_status), n = Inf, width = Inf)

# guardar los resultados de equivalencia
guardar_tabla(equivalencia_panel, "06_structural_barrier_equivalence_n29.csv")
guardar_tabla(resumen_equivalencia, "07_structural_equivalence_model_summary_n29.csv")
guardar_tabla(resumen_equivalencia_categoria, "08_structural_equivalence_category_summary_n29.csv")

# visualizar la equivalencia del modelo principal
datos_equivalencia <- equivalencia_panel |>
  dplyr::filter(model == "Primary model", !is.na(p_equivalence)) |>
  dplyr::mutate(gene_symbol = forcats::fct_reorder(gene_symbol, log2FoldChange))

colores_equivalencia <- c("Equivalent (panel FDR < 0.05)" = "#315C96", "Equivalent (nominal p < 0.05)" = "#67A58B", "Equivalence not established" = "grey65")

p_equivalencia <- ggplot(datos_equivalencia, aes(log2FoldChange, gene_symbol, color = equivalence_status)) +
  annotate("rect", xmin = -margen_equivalencia, xmax = margen_equivalencia, ymin = -Inf, ymax = Inf, fill = "#E7EFF8", alpha = 0.6) +
  geom_vline(xintercept = c(-margen_equivalencia, margen_equivalencia), linetype = "dashed", color = "#315C96") +
  geom_vline(xintercept = 0, color = "grey60") +
  geom_errorbar(aes(xmin = ci90_low, xmax = ci90_high), orientation = "y", width = 0.15, linewidth = 0.7) +
  geom_point(size = 3) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = colores_equivalencia) +
  labs(title = "Exploratory equivalence of structural epithelial gene expression", subtitle = "Primary model | Equivalence margin: ±0.5 log2FC | n = 29", x = "log2 fold change (Asthma vs Control)", y = NULL, color = "Equivalence evidence", caption = "Points show estimated effects; lines indicate 90% Wald confidence intervals. The shaded area represents the predefined equivalence margin. BH correction is applied across the structural panel.") +
  theme_classic(base_size = 12) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "bottom", legend.box = "vertical", plot.title = element_text(face = "bold"))

print(p_equivalencia)
guardar_figura(p_equivalencia, "03_structural_barrier_equivalence_n29", 13, 9)

# 7. generar el mapa de calor de los genes significativos
# seleccionar los genes epiteliales significativos en el modelo principal
genes_heatmap <- resultados_panel |>
  dplyr::filter(model == "Primary model", !is.na(padj), padj < 0.05, !is.na(gene_id)) |>
  dplyr::arrange(padj)

print(genes_heatmap |> dplyr::select(gene_symbol, category, log2FoldChange, padj), n = Inf)

if (nrow(genes_heatmap) > 0) {
  
  # obtener la expresion vst y estandarizar por gen
  matriz_heatmap <- matriz_vst[genes_heatmap$gene_id, , drop = FALSE]
  rownames(matriz_heatmap) <- genes_heatmap$gene_symbol
  
  matriz_heatmap <- matriz_heatmap[apply(matriz_heatmap, 1, sd) > 0, , drop = FALSE]
  matriz_heatmap <- t(scale(t(matriz_heatmap)))
  stopifnot(all(is.finite(matriz_heatmap)))
  
  # ordenar las muestras por grupo clinico y cohorte
  metadata_heatmap <- manifest |>
    dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source)) |>
    dplyr::arrange(rnaseq_group, recruitment_source, bal_eos_pct)
  
  matriz_heatmap <- matriz_heatmap[, metadata_heatmap$srr, drop = FALSE]
  
  # preparar las anotaciones de muestras y genes
  anotacion_muestras <- data.frame(
    "Clinical group" = metadata_heatmap$rnaseq_group,
    "Recruitment cohort" = metadata_heatmap$recruitment_source,
    "BAL eosinophils (%)" = metadata_heatmap$bal_eos_pct,
    row.names = metadata_heatmap$srr,
    check.names = FALSE
  )
  
  anotacion_filas <- genes_heatmap |>
    dplyr::filter(gene_symbol %in% rownames(matriz_heatmap)) |>
    dplyr::select(gene_symbol, category) |>
    as.data.frame()
  
  rownames(anotacion_filas) <- anotacion_filas$gene_symbol
  anotacion_filas$gene_symbol <- NULL
  names(anotacion_filas) <- "Biological category"
  
  colores_anotacion <- list(
    "Clinical group" = colores,
    "Recruitment cohort" = c(ABRIDGE = "#67A58B", CABFIR = "#9870B0"),
    "BAL eosinophils (%)" = c("white", "#C76C59"),
    "Biological category" = c("Cell adhesion" = "#6388B5", "Epithelial differentiation" = "#9870B0", "Mucus regulation" = "#67A58B", "Epithelial secretory response" = "#D9A441", "Epithelial inflammation" = "#C76C59", "Tight junction" = "#739DAB", "Innate defense" = "#A79A87")
  )
  
  # definir las separaciones entre grupos
  grupos_heatmap <- interaction(metadata_heatmap$rnaseq_group, metadata_heatmap$recruitment_source, drop = TRUE)
  separaciones <- which(as.character(head(grupos_heatmap, -1)) != as.character(tail(grupos_heatmap, -1)))
  
  # definir una escala simetrica de expresion
  limite_z <- max(abs(matriz_heatmap))
  escala_heatmap <- seq(-limite_z, limite_z, length.out = 101)
  colores_heatmap <- grDevices::colorRampPalette(c("#315C96", "white", "#C76C59"))(100)
  
  # generar el mapa de calor
  p_heatmap <- pheatmap::pheatmap(
    matriz_heatmap,
    cluster_rows = nrow(matriz_heatmap) > 1,
    cluster_cols = FALSE,
    annotation_col = anotacion_muestras,
    annotation_row = anotacion_filas,
    annotation_colors = colores_anotacion,
    annotation_names_row = FALSE,
    gaps_col = separaciones,
    color = colores_heatmap,
    breaks = escala_heatmap,
    show_colnames = FALSE,
    border_color = NA,
    fontsize_row = 11,
    fontsize = 10,
    main = "Expression of significant epithelial genes in asthma"
  )
  
  ggplot2::ggsave(file.path(figdir, "04_significant_epithelial_genes_heatmap_n29.png"), plot = p_heatmap$gtable, width = 13, height = 6, dpi = 300, bg = "white")
  guardar_tabla(as.data.frame(matriz_heatmap) |> tibble::rownames_to_column("gene_symbol"), "09_significant_epithelial_genes_vst_zscores_n29.csv")
}

# 8. caracterizar los genes persistentes en los tres modelos
# conservar los genes identificados mediante el analisis global
stopifnot(nrow(genes_persistentes) > 0, all(genes_persistentes$gene_id %in% rownames(matriz_vst)))

# organizar los resultados y calcular los fold changes
tabla_persistentes <- genes_persistentes |>
  dplyr::select(gene_id, gene_symbol, gene_name, entrez_id, log2fc_base, lfcse_base, padj_base, log2fc_bal, lfcse_bal, padj_bal, log2fc_edad_sexo, lfcse_edad_sexo, padj_edad_sexo) |>
  dplyr::mutate(fold_change_primary = 2^log2fc_base, fold_change_bal = 2^log2fc_bal, fold_change_age_sex = 2^log2fc_edad_sexo, delta_log2fc_bal = log2fc_bal - log2fc_base, delta_log2fc_age_sex = log2fc_edad_sexo - log2fc_base) |>
  dplyr::arrange(padj_base)

print(tabla_persistentes, n = Inf, width = Inf)
guardar_tabla(tabla_persistentes, "10_persistent_gene_characterization_n29.csv")

# extraer los efectos de los tres modelos
datos_persistentes <- purrr::imap_dfr(resultados_modelos, function(datos, nombre) {
  datos |>
    dplyr::filter(gene_id %in% genes_persistentes$gene_id) |>
    dplyr::mutate(model = nombre, ci_low = log2FoldChange - stats::qnorm(0.975) * lfcSE, ci_high = log2FoldChange + stats::qnorm(0.975) * lfcSE)
}) |>
  dplyr::mutate(model = factor(model, levels = names(resultados_modelos)), gene_symbol = factor(gene_symbol, levels = rev(tabla_persistentes$gene_symbol)))

# visualizar los efectos persistentes
posicion <- ggplot2::position_dodge(width = 0.6)

p_persistentes <- ggplot(datos_persistentes, aes(log2FoldChange, gene_symbol, color = model, group = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.12, linewidth = 0.8, position = posicion) +
  geom_point(size = 3.5, position = posicion) +
  scale_color_manual(values = colores_modelos) +
  labs(title = "Persistent asthma-associated differentially expressed genes", subtitle = "Significant in all three DESeq2 models | FDR < 0.05 | n = 29", x = "log2 fold change (Asthma vs Control)", y = NULL, color = "Statistical model", caption = "Points show estimated log2 fold changes; lines represent unadjusted 95% Wald confidence intervals.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

print(p_persistentes)
guardar_figura(p_persistentes, "05_persistent_genes_effect_comparison_n29", 11, 5)

# 9. visualizar la expresion individual de los genes persistentes
# extraer los conteos normalizados de cada participante
datos_expresion <- conteos_norm[genes_persistentes$gene_id, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column("gene_id") |>
  tidyr::pivot_longer(-gene_id, names_to = "srr", values_to = "normalized_count") |>
  dplyr::left_join(genes_persistentes |> dplyr::select(gene_id, gene_symbol), by = "gene_id", relationship = "many-to-one") |>
  dplyr::left_join(manifest |> dplyr::select(srr, rnaseq_group, recruitment_source, age, sex, bal_eos_pct), by = "srr", relationship = "many-to-one") |>
  dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), gene_symbol = factor(gene_symbol, levels = tabla_persistentes$gene_symbol), log2_normalized_count = log2(normalized_count + 1))

stopifnot(nrow(datos_expresion) == nrow(genes_persistentes) * 29, !anyNA(datos_expresion$rnaseq_group))

# resumir la expresion por grupo clinico
resumen_expresion <- datos_expresion |>
  dplyr::group_by(gene_symbol, rnaseq_group) |>
  dplyr::summarise(n = dplyr::n(), median_normalized_count = median(normalized_count), q1 = quantile(normalized_count, 0.25), q3 = quantile(normalized_count, 0.75), min_count = min(normalized_count), max_count = max(normalized_count), .groups = "drop")

print(resumen_expresion, n = Inf, width = Inf)

guardar_tabla(datos_expresion, "11_persistent_genes_individual_expression_n29.csv")
guardar_tabla(resumen_expresion, "12_persistent_genes_expression_summary_n29.csv")

# visualizar la expresion por grupo clinico
p_expresion <- ggplot(datos_expresion, aes(rnaseq_group, log2_normalized_count, color = rnaseq_group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.15) +
  geom_point(aes(shape = recruitment_source), position = position_jitter(width = 0.12, height = 0, seed = 42), size = 2.7, alpha = 0.85) +
  facet_wrap(~gene_symbol, scales = "free_y", nrow = 1) +
  scale_color_manual(values = colores) +
  labs(title = "Individual expression of persistent asthma-associated genes", subtitle = "DESeq2 normalized counts | 14 asthma and 15 control participants", x = NULL, y = "log2(normalized counts + 1)", color = "Clinical group", shape = "Recruitment cohort", caption = "Each point represents one participant. Normalized expression values are descriptive and are not adjusted for clinical covariates.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "italic", size = 13), plot.title = element_text(face = "bold"))

print(p_expresion)
guardar_figura(p_expresion, "06_persistent_genes_individual_expression_n29", 12, 6)

# explorar la relacion entre expresion y eosinofilos en bal
datos_vst_persistentes <- matriz_vst[genes_persistentes$gene_id, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column("gene_id") |>
  tidyr::pivot_longer(-gene_id, names_to = "srr", values_to = "expression_vst") |>
  dplyr::left_join(datos_expresion |> dplyr::select(gene_id, srr, gene_symbol, rnaseq_group, recruitment_source, bal_eos_pct), by = c("gene_id", "srr"), relationship = "one-to-one")

# visualizar la expresion frente a la inflamacion eosinofilica
p_expresion_bal <- ggplot(datos_vst_persistentes, aes(bal_eos_pct, expression_vst, color = rnaseq_group, shape = recruitment_source)) +
  geom_point(size = 2.8, alpha = 0.85) +
  facet_wrap(~gene_symbol, scales = "free_y", nrow = 1) +
  scale_color_manual(values = colores) +
  labs(title = "Persistent gene expression and BAL eosinophils", subtitle = "Exploratory participant-level analysis | n = 29", x = "BAL eosinophils (%)", y = "VST expression", color = "Clinical group", shape = "Recruitment cohort", caption = "BAL eosinophils represent airway inflammation, not directly measured cellular proportions in the bronchial epithelial samples.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "italic", size = 13), plot.title = element_text(face = "bold"))

print(p_expresion_bal)
guardar_figura(p_expresion_bal, "07_persistent_genes_bal_eosinophils_n29", 12, 6)

# evaluar la asociacion con bal ajustando por grupo y cohorte
asociaciones_bal <- datos_vst_persistentes |>
  dplyr::group_by(gene_symbol) |>
  dplyr::group_modify(~{
    modelo <- stats::lm(expression_vst ~ recruitment_source + rnaseq_group + bal_eos_pct, data = .x)
    broom::tidy(modelo, conf.int = TRUE) |>
      dplyr::filter(term == "bal_eos_pct") |>
      dplyr::transmute(n_samples = stats::nobs(modelo), estimate = estimate, std_error = std.error, ci_low = conf.low, ci_high = conf.high, pvalue = p.value)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))

print(asociaciones_bal, n = Inf, width = Inf)
guardar_tabla(asociaciones_bal, "13_persistent_genes_bal_associations_n29.csv")

# 10. exportar las tablas resumen y documentar la reproducibilidad
# definir la funcion de exportacion sin redondear los conteos
# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, titulo = NULL, ancho = 12, alto = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}

# preparar la tabla resumen del panel epitelial
tabla_panel_presentacion <- resumen_panel |>
  dplyr::select(Model = model, `Biological group` = analysis_group, Genes = n_genes, Tested = n_tested, Significant = significant_fdr05, Upregulated = upregulated, Downregulated = downregulated)

guardar_tabla_jpg(tabla_panel_presentacion, "08_epithelial_analysis_summary_n29", "Differential epithelial gene expression across models", 14, 3.5)

# preparar la tabla resumen de equivalencia
tabla_equivalencia_presentacion <- resumen_equivalencia |>
  dplyr::select(Model = model, Genes = n_genes, Tested = n_tested, `Nominal equivalence` = equivalent_nominal, `FDR-adjusted equivalence` = equivalent_fdr05)

guardar_tabla_jpg(tabla_equivalencia_presentacion, "09_structural_equivalence_summary_n29", "Exploratory equivalence of structural epithelial genes", 12, 2.5)

# preparar la tabla de los genes persistentes
tabla_persistentes_presentacion <- tabla_persistentes |>
  dplyr::transmute(Gene = gene_symbol, `Primary log2FC` = round(log2fc_base, 2), `Primary FDR` = formatC(padj_base, format = "e", digits = 2), `BAL log2FC` = round(log2fc_bal, 2), `BAL FDR` = formatC(padj_bal, format = "e", digits = 2), `Age/sex log2FC` = round(log2fc_edad_sexo, 2), `Age/sex FDR` = formatC(padj_edad_sexo, format = "e", digits = 2))

guardar_tabla_jpg(tabla_persistentes_presentacion, "10_persistent_genes_summary_n29", "Persistent asthma-associated differentially expressed genes", 13, 2.5)

# preparar la tabla de asociaciones con bal
tabla_bal_presentacion <- asociaciones_bal |>
  dplyr::transmute(Gene = gene_symbol, Samples = n_samples, Estimate = round(estimate, 3), SE = round(std_error, 3), `95% CI lower` = round(ci_low, 3), `95% CI upper` = round(ci_high, 3), `P-value` = formatC(pvalue, format = "e", digits = 2), FDR = formatC(padj, format = "e", digits = 2))

guardar_tabla_jpg(tabla_bal_presentacion, "11_persistent_genes_bal_associations_n29", "Exploratory associations between gene expression and BAL eosinophils", 13, 2.5)

# documentar las versiones de los paquetes utilizados
paquetes <- c("tidyverse", "DESeq2", "SummarizedExperiment", "pheatmap", "gridExtra", "ggplot2", "broom")
versiones <- tibble(package = paquetes, version = vapply(paquetes, function(p) as.character(packageVersion(p)), character(1)))

print(versiones, n = Inf)
guardar_tabla(versiones, "14_epithelial_package_versions_n29.csv")
writeLines(R.version.string, file.path(tabdir, "epithelial_R_version_n29.txt"))


# documentar la cobertura del panel epitelial
tabla_cobertura_panel <- cobertura_panel |> dplyr::group_by(analysis_group) |> dplyr::summarise(Selected = dplyr::n(), Available = sum(available), Missing = sum(!available), .groups = "drop") |> dplyr::rename(`Analysis group` = analysis_group)

guardar_tabla_jpg(tabla_cobertura_panel, "12_epithelial_gene_panel_coverage_n29", titulo = "Coverage of the selected epithelial gene panel", ancho = 12)
