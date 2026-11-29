# 1. preparar el entorno y las muestras emparejadas
library(tidyverse)
library(GEOquery)
library(limma)
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggrepel)
library(patchwork)

setwd("/Volumes/BACKUPS/asma_multiomics")

tabdir <- "results/dna_methylation/tables"
figdir <- "results/dna_methylation/figures"
qcdir <- "results/gene_expression/figures"
purrr::walk(c(tabdir, figdir, qcdir), ~dir.create(.x, recursive = TRUE, showWarnings = FALSE))

colores <- c(Control = "#C76C59", Asthma = "#315C96")
guardar_tabla <- function(x, nombre) write.csv(x, file.path(tabdir, nombre), row.names = FALSE)
guardar_figura <- function(p, nombre, ancho = 10, alto = 6, directorio = figdir) { ggplot2::ggsave(file.path(directorio, paste0(nombre, ".png")), p, width = ancho, height = alto, dpi = 300, bg = "white"); ggplot2::ggsave(file.path(directorio, paste0(nombre, ".pdf")), p, width = ancho, height = alto, bg = "white") }

# utilizar el mapeo canonico de las 31 muestras
manifest <- read.csv("data/metadata/multiomics_canonical_sample_mapping_n31.csv") |> tibble::as_tibble() |> dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex), age = as.numeric(age))
stopifnot(nrow(manifest) == 31, !anyDuplicated(manifest$srr), !anyDuplicated(manifest$methylation_gsm), !anyNA(manifest[, c("srr", "methylation_gsm", "age", "sex", "rnaseq_group", "recruitment_source")]))
print(manifest |> dplyr::count(recruitment_source, rnaseq_group), n = Inf)

# 2. cargar las matrices de metilacion y anotar las sondas
# los m-values proceden de las muestras procesadas de gse201872
matriz_m <- readRDS("results/dna_methylation/methylation_mvalues_n31.rds")
matriz_m <- matriz_m[, manifest$methylation_gsm, drop = FALSE]
matriz_beta <- plogis(matriz_m * log(2))
stopifnot(ncol(matriz_m) == 31, all(is.finite(matriz_m)), identical(colnames(matriz_m), manifest$methylation_gsm))

# recuperar la anotacion genomica de la plataforma
tabla_gpl <- GEOquery::Table(GEOquery::getGEO("GPL13534"))
anotacion_cpg <- tabla_gpl |> dplyr::filter(ID %in% rownames(matriz_m)) |> dplyr::select(ID, CHR, MAPINFO, UCSC_RefGene_Name, UCSC_RefGene_Group)
stopifnot(nrow(anotacion_cpg) == nrow(matriz_m), !anyDuplicated(anotacion_cpg$ID))

# conservar la correspondencia entre gen y region en anotaciones multiples
anotar_genes <- function(genes, regiones = NULL) {
  datos <- anotacion_cpg |> dplyr::filter(!is.na(UCSC_RefGene_Name), UCSC_RefGene_Name != "", !is.na(UCSC_RefGene_Group), UCSC_RefGene_Group != "") |> dplyr::mutate(pares = purrr::map2(UCSC_RefGene_Name, UCSC_RefGene_Group, function(g, r) { gs <- trimws(strsplit(g, ";", fixed = TRUE)[[1]]); rs <- trimws(strsplit(r, ";", fixed = TRUE)[[1]]); stopifnot(length(gs) == length(rs)); tibble::tibble(gene_symbol = gs, gene_region = rs) })) |> tidyr::unnest(pares) |> dplyr::filter(gene_symbol %in% genes)
  if (!is.null(regiones)) datos <- datos |> dplyr::filter(gene_region %in% regiones)
  datos |> dplyr::distinct(ID, gene_symbol, gene_region, .keep_all = TRUE) |> dplyr::rename(cpg_id = ID)
}

# 3. evaluar la distribucion y variabilidad de la metilacion
# comparar las distribuciones de beta entre muestras
set.seed(123)
probes_qc <- sample(rownames(matriz_beta), min(3000, nrow(matriz_beta)))
datos_beta <- matriz_beta[probes_qc, , drop = FALSE] |> as.data.frame() |> tibble::rownames_to_column("cpg_id") |> tidyr::pivot_longer(-cpg_id, names_to = "methylation_gsm", values_to = "beta") |> dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group), by = "methylation_gsm")

p_beta <- ggplot(datos_beta, aes(beta, group = methylation_gsm, color = rnaseq_group)) + geom_density(alpha = 0.35, linewidth = 0.4) + scale_color_manual(values = colores) + labs(title = "DNA methylation distributions", subtitle = "3,000 randomly selected CpG probes | 31 participants", x = "DNA methylation beta value (0 = unmethylated, 1 = fully methylated)", y = "Probability density", color = "Clinical group", caption = "Each curve represents one sample. Beta values were derived from processed methylation M-values.") + theme_classic(base_size = 12)
guardar_figura(p_beta, "01_beta_distributions_n31", 10, 6)

# calcular el pca sobre las 2000 sondas mas variables
varianzas_cpg <- matrixStats::rowVars(matriz_m)
names(varianzas_cpg) <- rownames(matriz_m)
probes_pca <- names(sort(varianzas_cpg, decreasing = TRUE))[seq_len(2000)]
pca_methyl <- prcomp(t(matriz_m[probes_pca, , drop = FALSE]), center = TRUE, scale. = FALSE)
varianza_methyl <- 100 * pca_methyl$sdev^2 / sum(pca_methyl$sdev^2)
pca_methyl_df <- as.data.frame(pca_methyl$x[, 1:3, drop = FALSE]) |> tibble::rownames_to_column("methylation_gsm") |> tibble::as_tibble() |> dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group, recruitment_source, age, sex), by = "methylation_gsm")

p_methyl <- ggplot(pca_methyl_df, aes(PC1, PC2, color = rnaseq_group, shape = recruitment_source)) + geom_point(size = 3) + scale_color_manual(values = colores) + labs(title = "Global DNA methylation variation", subtitle = "PCA of the 2,000 most variable CpG probes | n = 31", x = sprintf("PC1 (%.1f%% variance explained)", varianza_methyl[1]), y = sprintf("PC2 (%.1f%% variance explained)", varianza_methyl[2]), color = "Clinical group", shape = "Recruitment cohort", caption = "PCs represent major axes of variation in processed methylation M-values; they do not identify biological mechanisms.") + theme_classic(base_size = 12)
guardar_figura(p_methyl, "02_methylation_pca_n31", 10, 6)
guardar_tabla(pca_methyl_df, "01_methylation_pca_scores.csv")

# 4. analizar la metilacion diferencial
# modelo principal y sensibilidad ajustada por edad y sexo
ajustar_dmp <- function(formula) { diseno <- model.matrix(formula, data = manifest); stopifnot(qr(diseno)$rank == ncol(diseno)); modelo <- limma::eBayes(limma::lmFit(matriz_m, diseno)); limma::topTable(modelo, coef = "rnaseq_groupAsthma", number = Inf, adjust.method = "BH") |> tibble::rownames_to_column("cpg_id") |> tibble::as_tibble() |> dplyr::rename(delta_m = logFC, pvalue = P.Value, padj = adj.P.Val) }
resultados_dmp <- ajustar_dmp(~ recruitment_source + rnaseq_group)
resultados_dmp_ajustados <- ajustar_dmp(~ recruitment_source + age + sex + rnaseq_group)

# calcular diferencias descriptivas de metilacion beta
beta_asma <- rowMeans(matriz_beta[, manifest$rnaseq_group == "Asthma", drop = FALSE])
beta_control <- rowMeans(matriz_beta[, manifest$rnaseq_group == "Control", drop = FALSE])
resultados_dmp <- resultados_dmp |> dplyr::mutate(delta_beta = unname(beta_asma[cpg_id] - beta_control[cpg_id])) |> dplyr::left_join(anotacion_cpg |> dplyr::rename(cpg_id = ID), by = "cpg_id")

comparacion_dmp <- resultados_dmp |> dplyr::select(cpg_id, delta_m, delta_beta, pvalue, padj) |> dplyr::left_join(resultados_dmp_ajustados |> dplyr::select(cpg_id, delta_m_adjusted = delta_m, pvalue_adjusted = pvalue, padj_adjusted = padj), by = "cpg_id")
resumen_dmp <- tibble::tibble(model = c("Cohort + asthma", "Cohort + age + sex + asthma"), tested_cpg = nrow(matriz_m), fdr05 = c(sum(resultados_dmp$padj < 0.05, na.rm = TRUE), sum(resultados_dmp_ajustados$padj < 0.05, na.rm = TRUE)), fdr10 = c(sum(resultados_dmp$padj < 0.10, na.rm = TRUE), sum(resultados_dmp_ajustados$padj < 0.10, na.rm = TRUE)))
print(resumen_dmp)

guardar_tabla(resultados_dmp, "02_differential_methylation_n31.csv")
guardar_tabla(comparacion_dmp, "03_dmp_age_sex_sensitivity.csv")
guardar_tabla(resumen_dmp, "04_dmp_model_summary.csv")

# visualizar las sondas exploratorias a fdr < 0.10
cpg_exploratorias <- resultados_dmp |> dplyr::filter(!is.na(padj), padj < 0.10)
p_dmp <- ggplot(resultados_dmp, aes(delta_beta, -log10(pmax(pvalue, .Machine$double.xmin)))) + geom_point(color = "grey75", alpha = 0.45, size = 0.7) + geom_point(data = cpg_exploratorias, aes(color = delta_beta > 0), size = 2) + scale_color_manual(values = c("FALSE" = unname(colores["Control"]), "TRUE" = unname(colores["Asthma"])), labels = c("FALSE" = "Lower in asthma", "TRUE" = "Higher in asthma"), name = "Exploratory CpGs") + labs(title = "Differential DNA methylation in asthma", subtitle = sprintf("Limma adjusted for recruitment cohort | n = 31 | FDR < 0.05: %d; FDR < 0.10: %d", resumen_dmp$fdr05[1], resumen_dmp$fdr10[1]), x = "Mean beta difference (Asthma - Control)", y = "-log10(unadjusted p-value)", caption = "X-axis: descriptive beta difference. Statistical tests use M-values adjusted for recruitment cohort; highlighted CpGs are exploratory.") + theme_classic(base_size = 12)
guardar_figura(p_dmp, "03_differential_methylation_volcano_n31", 11, 6)

# 5. comparar las cpg exploratorias entre cohortes
if (nrow(cpg_exploratorias) > 0) {
  datos_cpg <- matriz_beta[cpg_exploratorias$cpg_id, , drop = FALSE] |> as.data.frame() |> tibble::rownames_to_column("cpg_id") |> tidyr::pivot_longer(-cpg_id, names_to = "methylation_gsm", values_to = "beta") |> dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group, recruitment_source), by = "methylation_gsm")
  efectos_cohorte <- datos_cpg |> dplyr::group_by(cpg_id, recruitment_source, rnaseq_group) |> dplyr::summarise(mean_beta = mean(beta), .groups = "drop") |> tidyr::pivot_wider(names_from = rnaseq_group, values_from = mean_beta) |> dplyr::mutate(delta_beta = Asthma - Control)
  guardar_tabla(efectos_cohorte, "05_exploratory_cpg_cohort_effects.csv")
  p_cohortes <- ggplot(datos_cpg, aes(rnaseq_group, beta, color = rnaseq_group)) + geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.15) + geom_jitter(width = 0.12, size = 1.5) + facet_grid(cpg_id ~ recruitment_source, scales = "free_y") + scale_color_manual(values = colores) + labs(title = "Exploratory CpG methylation by recruitment cohort", subtitle = "CpGs selected at genome-wide FDR < 0.10 | n = 31", x = NULL, y = "DNA methylation beta value (0-1)", caption = "Each point represents one participant. Cohort-stratified differences are descriptive and exploratory.") + theme_bw(base_size = 10) + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  guardar_figura(p_cohortes, "04_exploratory_cpgs_by_cohort_n31", 10, max(6, nrow(cpg_exploratorias) * 1.3))
}

# 6. preparar rnaseq e identificar genes disponibles
# cargar los modelos deseq2 con la misma normalizacion original
dds_rnaseq <- readRDS("results/gene_expression/dds_fitted_original_design_n31.rds")
dds_ajustado <- readRDS("results/gene_expression/dds_fitted_age_sex_adjusted_n31.rds")
stopifnot(setequal(colnames(dds_rnaseq), manifest$srr), !is.null(DESeq2::normalizationFactors(dds_rnaseq)), isTRUE(all.equal(DESeq2::normalizationFactors(dds_rnaseq), DESeq2::normalizationFactors(dds_ajustado))))

# conservar alpha = 0.1 para reproducir el filtrado independiente original
res_control <- DESeq2::results(dds_rnaseq, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)
res_ajustado <- DESeq2::results(dds_ajustado, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)

matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds_rnaseq, blind = FALSE))[, manifest$srr, drop = FALSE]
ids_ensembl <- sub("\\..*$", "", rownames(matriz_vst))
simbolos <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ids_ensembl), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
anotacion_rnaseq <- tibble(gene_id = rownames(matriz_vst), gene_symbol = unname(simbolos[ids_ensembl]), mean_vst = rowMeans(matriz_vst))
representantes <- anotacion_rnaseq |> dplyr::filter(!is.na(gene_symbol)) |> dplyr::filter(gene_symbol != "TJP1" | gene_id == "ENSG00000104067") |> dplyr::group_by(gene_symbol) |> dplyr::slice_max(mean_vst, n = 1, with_ties = FALSE) |> dplyr::ungroup()

# verificar la seleccion del identificador canonico de tjp1
stopifnot(any(representantes$gene_symbol == "TJP1" & representantes$gene_id == "ENSG00000104067"))
print(anotacion_rnaseq |> dplyr::filter(gene_symbol == "TJP1") |> dplyr::select(gene_id, gene_symbol, mean_vst), n = Inf)

tabla_de_control <- as.data.frame(res_control) |> tibble::rownames_to_column("gene_id") |> tibble::as_tibble() |> dplyr::left_join(anotacion_rnaseq |> dplyr::select(gene_id, gene_symbol), by = "gene_id")
tabla_de_ajustado <- as.data.frame(res_ajustado) |> tibble::rownames_to_column("gene_id") |> tibble::as_tibble()

resumen_de <- tibble(model = c("Original design", "Age and sex adjusted"), n_samples = 31, fdr05 = c(sum(res_control$padj < 0.05, na.rm = TRUE), sum(res_ajustado$padj < 0.05, na.rm = TRUE)))
print(resumen_de)
guardar_tabla(resumen_de, "06_rnaseq_model_summary.csv")

# 7. evaluar la expresion diferencial del panel estructural
# definir las 17 asociaciones gen-categoria del panel
panel_estructural <- tibble::tribble(
  ~gene_symbol, ~category,
  "CDH1", "Cell adhesion",
  "CDH26", "Cell adhesion",
  "DSC2", "Cell adhesion",
  "DSG2", "Cell adhesion",
  "EPCAM", "Cell adhesion",
  "JUP", "Cell adhesion",
  "KRT18", "Epithelial differentiation",
  "KRT19", "Epithelial differentiation",
  "KRT5", "Epithelial differentiation",
  "KRT8", "Epithelial differentiation",
  "SCEL", "Epithelial differentiation",
  "CLDN1", "Tight junction",
  "CLDN18", "Tight junction",
  "CLDN4", "Tight junction",
  "OCLN", "Tight junction",
  "TJP1", "Tight junction",
  "TJP2", "Tight junction"
)

# nota: documentar por separado la seleccion bibliografica y la reclasificacion de cdh26
de_panel <- tabla_de_control |> dplyr::filter(gene_id %in% representantes$gene_id, gene_symbol %in% panel_estructural$gene_symbol) |> dplyr::inner_join(panel_estructural, by = "gene_symbol") |> dplyr::left_join(tabla_de_ajustado |> dplyr::select(gene_id, lfc_adjusted = log2FoldChange, padj_adjusted = padj), by = "gene_id") |> dplyr::mutate(ci_low = log2FoldChange - stats::qnorm(0.975) * lfcSE, ci_high = log2FoldChange + stats::qnorm(0.975) * lfcSE, padj_panel = p.adjust(pvalue, method = "BH"), significance = dplyr::case_when(padj < 0.05 ~ "Genome-wide FDR < 0.05", padj_panel < 0.05 ~ "Panel-only FDR < 0.05", TRUE ~ "Not significant")) |> dplyr::arrange(category, gene_symbol)
stopifnot(nrow(de_panel) == 17)
print(de_panel |> dplyr::select(gene_symbol, category, log2FoldChange, padj, lfc_adjusted, padj_adjusted), n = Inf)
guardar_tabla(de_panel, "07_structural_barrier_de_comparison.csv")

# visualizar los efectos e intervalos de confianza
datos_forest <- de_panel |> dplyr::mutate(gene_symbol = forcats::fct_reorder(gene_symbol, log2FoldChange))
p_forest <- ggplot(datos_forest, aes(log2FoldChange, gene_symbol, color = significance)) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") + geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.15, linewidth = 0.6) + geom_point(size = 2.7) + facet_grid(category ~ ., scales = "free_y", space = "free_y") + scale_color_manual(values = c("Genome-wide FDR < 0.05" = "#315C96", "Panel-only FDR < 0.05" = "#C76C59", "Not significant" = "grey60")) + labs(title = "Structural epithelial barrier gene expression in asthma", subtitle = "DESeq2 adjusted for recruitment cohort | 31 matched participants", x = "log2 fold change (Asthma vs Control)", y = NULL, color = "Statistical evidence", caption = "Points indicate estimated log2 fold changes; lines show unadjusted 95% Wald confidence intervals. Positive values indicate higher expression in asthma. Panel-only FDR is exploratory.") + theme_classic(base_size = 11) + theme(strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "bottom")
guardar_figura(p_forest, "05_structural_barrier_de_forest_n31", 11, 8)

# 8. integrar metilacion y expresion del panel estructural
# seleccionar cpg cercanas al inicio de la transcripcion
regiones_panel <- c("TSS200", "TSS1500", "5'UTR", "1stExon")
anotacion_panel <- anotar_genes(panel_estructural$gene_symbol, regiones_panel) |> dplyr::distinct(cpg_id, gene_symbol, .keep_all = TRUE)

cobertura_panel <- panel_estructural |> dplyr::left_join(anotacion_panel |> dplyr::count(gene_symbol, name = "n_cpg"), by = "gene_symbol") |> dplyr::left_join(representantes |> dplyr::select(gene_symbol, gene_id), by = "gene_symbol") |> dplyr::mutate(n_cpg = tidyr::replace_na(n_cpg, 0L), available_both = n_cpg > 0 & !is.na(gene_id))
print(cobertura_panel, n = Inf)
guardar_tabla(cobertura_panel, "08_structural_barrier_multiomics_coverage.csv")

# calcular la metilacion promedio por gen y participante
panel_integrable <- cobertura_panel |> dplyr::filter(available_both)
datos_panel <- purrr::map_dfr(seq_len(nrow(panel_integrable)), function(i) { gen <- panel_integrable$gene_symbol[i]; cpgs <- anotacion_panel$cpg_id[anotacion_panel$gene_symbol == gen]; tibble(gene_symbol = gen, srr = manifest$srr, meth = colMeans(matriz_m[cpgs, manifest$methylation_gsm, drop = FALSE]), expr = as.numeric(matriz_vst[panel_integrable$gene_id[i], manifest$srr]), recruitment_source = manifest$recruitment_source, rnaseq_group = manifest$rnaseq_group, age = manifest$age, sex = manifest$sex) }) |> dplyr::group_by(gene_symbol) |> dplyr::mutate(meth_z = as.numeric(scale(meth))) |> dplyr::ungroup()
stopifnot(nrow(datos_panel) == nrow(panel_integrable) * 31, all(is.finite(datos_panel$meth_z)))

# evaluar asociaciones ajustadas y su sensibilidad a las muestras atipicas
ajustar_panel <- function(datos) datos |> dplyr::group_by(gene_symbol) |> dplyr::group_modify(~{ modelo <- lm(expr ~ meth_z + recruitment_source + age + sex + rnaseq_group, data = .x); broom::tidy(modelo) |> dplyr::filter(term == "meth_z") |> dplyr::transmute(beta = estimate, pvalue = p.value) }) |> dplyr::ungroup() |> dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))
resultados_panel <- ajustar_panel(datos_panel)
resultados_panel_n29 <- ajustar_panel(datos_panel |> dplyr::filter(!srr %in% c("SRR19020907", "SRR19020966")))

comparacion_panel <- resultados_panel |> dplyr::left_join(resultados_panel_n29 |> dplyr::rename(beta_n29 = beta, pvalue_n29 = pvalue, padj_n29 = padj), by = "gene_symbol") |> dplyr::arrange(pvalue)
print(comparacion_panel, n = Inf)
guardar_tabla(comparacion_panel, "09_barrier_methylation_expression_sensitivity.csv")

# nota: el promedio de m-values puede ocultar efectos divergentes entre cpg
# no interpretar estas asociaciones como evidencia de regulacion causal

# 9. evaluar las asociaciones multiomicas exploratorias
# genes seleccionados durante el analisis exploratorio
genes_exploratorios <- c("CHI3L1", "GJB2", "GRK5", "RXFP4", "TEAD3", "CDH26", "NOS2", "CDH1", "TJP1")
pares_exp <- anotar_genes(genes_exploratorios) |> dplyr::distinct(cpg_id, gene_symbol, .keep_all = TRUE) |> dplyr::inner_join(representantes |> dplyr::select(gene_symbol, gene_id), by = "gene_symbol")

# construir observaciones emparejadas
datos_exp <- purrr::map_dfr(seq_len(nrow(pares_exp)), function(i) { par <- pares_exp[i, ]; tibble(gene_symbol = par$gene_symbol, cpg_id = par$cpg_id, srr = manifest$srr, methyl_m = as.numeric(matriz_m[par$cpg_id, manifest$methylation_gsm]), expression_vst = as.numeric(matriz_vst[par$gene_id, manifest$srr]), recruitment_source = manifest$recruitment_source, rnaseq_group = manifest$rnaseq_group, age = manifest$age, sex = manifest$sex) }) |> dplyr::group_by(gene_symbol, cpg_id) |> dplyr::mutate(methyl_z = as.numeric(scale(methyl_m))) |> dplyr::ungroup()
stopifnot(nrow(datos_exp) == nrow(pares_exp) * 31, all(is.finite(datos_exp$methyl_z)))

# analizar las asociaciones por cpg con correccion bh entre los pares seleccionados
ajustar_exploratorio <- function(datos, formula) datos |> dplyr::group_by(gene_symbol, cpg_id) |> dplyr::group_modify(~{ modelo <- lm(formula, data = .x); broom::tidy(modelo) |> dplyr::filter(term == "methyl_z") |> dplyr::transmute(beta = estimate, pvalue = p.value) }) |> dplyr::ungroup() |> dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))
resultados_exp <- ajustar_exploratorio(datos_exp, expression_vst ~ methyl_z + recruitment_source + rnaseq_group)
resultados_exp_ajustados <- ajustar_exploratorio(datos_exp, expression_vst ~ methyl_z + recruitment_source + age + sex + rnaseq_group)

comparacion_exp <- resultados_exp |> dplyr::left_join(resultados_exp_ajustados |> dplyr::rename(beta_adjusted = beta, pvalue_adjusted = pvalue, padj_adjusted = padj), by = c("gene_symbol", "cpg_id")) |> dplyr::arrange(pvalue)
guardar_tabla(comparacion_exp, "10_exploratory_methylation_expression_pairs.csv")

# comprobar sensibilidad conjunta a edad, sexo, muestras atipicas y queratinizacion
marcadores_queratina <- representantes |> dplyr::filter(gene_symbol %in% c("KRT4", "KRT13"))
stopifnot(nrow(marcadores_queratina) == 2)
matriz_queratina <- matriz_vst[marcadores_queratina$gene_id, manifest$srr, drop = FALSE]
puntaje_queratina <- tibble(srr = manifest$srr, Keratinization = colMeans(t(scale(t(matriz_queratina)))))
datos_exp <- datos_exp |> dplyr::left_join(puntaje_queratina, by = "srr")

escenarios <- list(
  n31_age_sex = list(exclude = character(0), keratinization = FALSE),
  n31_with_keratinization = list(exclude = character(0), keratinization = TRUE),
  n29_age_sex = list(exclude = c("SRR19020907", "SRR19020966"), keratinization = FALSE),
  n29_with_keratinization = list(exclude = c("SRR19020907", "SRR19020966"), keratinization = TRUE)
)

# ajustar los modelos para cada escenario
sensibilidad_exp <- purrr::imap_dfr(escenarios, function(config, scenario) {
  datos <- datos_exp |> dplyr::filter(!srr %in% config$exclude)

  formula_modelo <- if (config$keratinization) {
    expression_vst ~ methyl_z + recruitment_source + age + sex + rnaseq_group + Keratinization
  } else {
    expression_vst ~ methyl_z + recruitment_source + age + sex + rnaseq_group
  }

  ajustar_exploratorio(datos, formula_modelo) |>
    dplyr::mutate(scenario = scenario)
})

# resumir los resultados
resumen_sensibilidad <- sensibilidad_exp |>
  dplyr::group_by(scenario) |>
  dplyr::summarise(
    n_pairs = dplyr::n(),
    fdr05 = sum(padj < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

print(resumen_sensibilidad, n = Inf)
guardar_tabla(sensibilidad_exp, "11_exploratory_multiomics_sensitivity.csv")

# visualizar las tres asociaciones destacadas con ajuste por cohorte y asma
datos_destacados <- datos_exp |> dplyr::filter(cpg_id %in% c("cg11381282", "cg19037327", "cg19081101")) |> dplyr::group_by(gene_symbol, cpg_id) |> dplyr::group_modify(~{ .x$methyl_resid <- resid(lm(methyl_z ~ recruitment_source + rnaseq_group, data = .x)); .x$expression_resid <- resid(lm(expression_vst ~ recruitment_source + rnaseq_group, data = .x)); .x }) |> dplyr::ungroup() |> dplyr::mutate(panel = paste(gene_symbol, cpg_id, sep = " | "))
p_integracion <- ggplot(datos_destacados, aes(methyl_resid, expression_resid, color = rnaseq_group, shape = recruitment_source)) + geom_point(size = 2.3, alpha = 0.9) + geom_smooth(aes(x = methyl_resid, y = expression_resid), inherit.aes = FALSE, method = "lm", formula = y ~ x, color = "grey35", fill = "grey80", se = TRUE, linewidth = 0.7) + facet_wrap(~panel, scales = "free", nrow = 1) + scale_color_manual(values = colores) + labs(title = "Exploratory methylation-expression associations", subtitle = "Matched RNA-seq and DNA methylation | n = 31", x = "Residual standardized CpG methylation (M-value z-score)", y = "Residual gene expression (VST)", color = "Clinical group", shape = "Recruitment cohort", caption = "Both variables are residualized for recruitment cohort and asthma status. Shaded bands show unadjusted 95% confidence intervals. Associations do not establish causality.") + theme_classic(base_size = 11) + theme(legend.position = "bottom")
print(p_integracion)
guardar_figura(p_integracion, "06_adjusted_exploratory_multiomics_n31", 14, 5.5)

# 10. generar la figura final de control de calidad de rnaseq
# obtener los indicadores de secuenciacion desde salmon
rutas_salmon <- file.path("results/pseudoalignment/salmon_quant_final", manifest$srr, "aux_info", "meta_info.json")
stopifnot(all(file.exists(rutas_salmon)))
qc_salmon <- purrr::map2_dfr(rutas_salmon, manifest$srr, function(path, srr) { info <- jsonlite::fromJSON(path); tibble(srr = srr, num_mapped = as.numeric(info$num_mapped), percent_mapped = as.numeric(info$percent_mapped)) })

# calcular pca sobre los 500 genes mas variables
variacion_genes <- apply(matriz_vst, 1, var)
genes_pca <- names(sort(variacion_genes, decreasing = TRUE))[seq_len(500)]
pca_rnaseq <- prcomp(t(matriz_vst[genes_pca, manifest$srr, drop = FALSE]), center = TRUE, scale. = FALSE)
varianza_pc <- 100 * pca_rnaseq$sdev^2 / sum(pca_rnaseq$sdev^2)

datos_qc <- as.data.frame(pca_rnaseq$x[, 1:3, drop = FALSE]) |> tibble::rownames_to_column("srr") |> tibble::as_tibble() |> dplyr::left_join(manifest |> dplyr::select(srr, rnaseq_group), by = "srr") |> dplyr::left_join(qc_salmon, by = "srr") |> dplyr::mutate(log_mapped = log10(num_mapped))

# calcular la expresion estandarizada de marcadores de hemoglobina
marcadores_hb <- representantes |> dplyr::filter(gene_symbol %in% c("HBB", "HBA1", "HBA2"))
stopifnot(nrow(marcadores_hb) >= 1)
matriz_hb <- matriz_vst[marcadores_hb$gene_id, datos_qc$srr, drop = FALSE]
datos_qc$hb_score <- colMeans(t(scale(t(matriz_hb))))

# identificar las dos muestras con caracteristicas atipicas
muestras_atipicas <- c("SRR19020907", "SRR19020966")
datos_qc <- datos_qc |> dplyr::mutate(label = if_else(srr %in% muestras_atipicas, srr, ""))
datos_atipicos <- datos_qc |> dplyr::filter(label != "")
stopifnot(nrow(datos_qc) == 31, nrow(datos_atipicos) == 2, all(is.finite(datos_qc$log_mapped)), all(is.finite(datos_qc$hb_score)))

# definir puntos y etiquetas comunes
capa_qc <- function() list(geom_point(size = 2.7, alpha = 0.85), geom_point(data = datos_atipicos, shape = 21, color = "black", fill = NA, size = 4.7, stroke = 1), ggrepel::geom_label_repel(data = datos_atipicos, aes(label = label), color = "black", fill = "white", size = 3, max.overlaps = Inf, seed = 42, show.legend = FALSE), scale_color_manual(values = colores), theme_classic(base_size = 11))

# a. pca de expresion global
figura_a <- ggplot(datos_qc, aes(PC1, PC2, color = rnaseq_group)) + capa_qc() + scale_x_continuous(expand = expansion(mult = c(0.08, 0.16))) + scale_y_continuous(expand = expansion(mult = c(0.10, 0.15))) + labs(title = "A. RNA-seq sample distribution", subtitle = "PCA of the 500 most variable genes", x = sprintf("PC1 (%.2f%% variance explained)", varianza_pc[1]), y = sprintf("PC2 (%.2f%% variance explained)", varianza_pc[2]))

# b. profundidad de secuenciacion frente a pc3
figura_b <- ggplot(datos_qc, aes(log_mapped, PC3, color = rnaseq_group)) + capa_qc() + labs(title = "B. Sequencing depth and PC3", subtitle = "Low-depth sample: SRR19020907", x = "log10(mapped fragments)", y = sprintf("PC3 (%.2f%% variance explained)", varianza_pc[3]))

# c. expresion de genes asociados con hemoglobina
figura_c <- ggplot(datos_qc, aes(log_mapped, hb_score, color = rnaseq_group)) + capa_qc() + labs(title = "C. Hemoglobin-associated expression", subtitle = paste("Available markers:", paste(marcadores_hb$gene_symbol, collapse = ", ")), x = "log10(mapped fragments)", y = "Mean hemoglobin marker z-score")

# combinar los paneles con una sola leyenda y una nota explicativa
figura_qc_final <- (figura_a + figura_b + figura_c + patchwork::plot_layout(guides = "collect")) + patchwork::plot_annotation(title = "RNA-seq quality control and atypical sample assessment", subtitle = "31 matched participants | Asthma vs Control", caption = sprintf("PC1-PC3 explain %.2f%% of variance among the selected genes. Black outlines identify two atypical samples retained in the primary analysis.", sum(varianza_pc[1:3]))) & theme(legend.position = "bottom", legend.title = element_blank())

print(figura_qc_final)
guardar_figura(figura_qc_final, "52_rnaseq_outlier_qc_final_n31", 17, 6.5, qcdir)
write.csv(datos_qc, file.path(qcdir, "52_rnaseq_outlier_qc_data_n31.csv"), row.names = FALSE)

# 11. resumir los resultados por nivel de evidencia
resumen_niveles <- tibble(level = c("Primary RNA-seq", "Secondary RNA-seq: age and sex", "Primary DNA methylation", "Secondary DNA methylation: age and sex", "Targeted structural barrier integration", "Exploratory CpG integration", "Exploratory CpG integration: age and sex"), n_tests = c(nrow(tabla_de_control), nrow(tabla_de_ajustado), nrow(resultados_dmp), nrow(resultados_dmp_ajustados), nrow(resultados_panel), nrow(resultados_exp), nrow(resultados_exp_ajustados)), fdr05 = c(sum(tabla_de_control$padj < 0.05, na.rm = TRUE), sum(tabla_de_ajustado$padj < 0.05, na.rm = TRUE), sum(resultados_dmp$padj < 0.05, na.rm = TRUE), sum(resultados_dmp_ajustados$padj < 0.05, na.rm = TRUE), sum(resultados_panel$padj < 0.05, na.rm = TRUE), sum(resultados_exp$padj < 0.05, na.rm = TRUE), sum(resultados_exp_ajustados$padj < 0.05, na.rm = TRUE)))
print(resumen_niveles, n = Inf)
guardar_tabla(resumen_niveles, "12_summary_by_analysis_level.csv")

# 12. documentar el entorno computacional
writeLines(capture.output(sessionInfo()), file.path(tabdir, "13_session_info.txt"))