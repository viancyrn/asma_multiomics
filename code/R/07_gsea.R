# 1. preparar el entorno y el ranking de rnaseq
library(tidyverse)
library(DESeq2)
library(msigdbr)
library(fgsea)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggrepel)

setwd("/Volumes/BACKUPS/asma_multiomics")

tabdir <- "results/gsea/tables"
figdir <- "results/gsea/figures"
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

colores <- c(Control = "#C76C59", Asthma = "#315C96")
guardar_tabla <- function(x, nombre) write.csv(x, file.path(tabdir, nombre), row.names = FALSE)
guardar_figura <- function(p, nombre, ancho = 10, alto = 6) {
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".png")), p, width = ancho, height = alto, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(figdir, paste0(nombre, ".pdf")), p, width = ancho, height = alto, bg = "white")
}

# cargar los modelos deseq2 definitivos
dds <- readRDS("results/gene_expression/dds_fitted_original_design_n31.rds")
dds_ajustado <- readRDS("results/gene_expression/dds_fitted_age_sex_adjusted_n31.rds")
stopifnot(ncol(dds) == 31, identical(colnames(dds), colnames(dds_ajustado)))

# utilizar la estadistica de wald como ranking para gsea
crear_ranking <- function(modelo) {
  res <- DESeq2::results(modelo, contrast = c("rnaseq_group", "Asthma", "Control"), alpha = 0.1)
  tabla <- tibble(gene_id = sub("\\..*$", "", rownames(res)), stat = res$stat) |>
    dplyr::filter(!is.na(gene_id), is.finite(stat)) |>
    dplyr::arrange(dplyr::desc(abs(stat))) |>
    dplyr::distinct(gene_id, .keep_all = TRUE)
  
  sort(stats::setNames(tabla$stat, tabla$gene_id), decreasing = TRUE)
}

ranking <- crear_ranking(dds)
ranking_ajustado <- crear_ranking(dds_ajustado)

stopifnot(length(ranking) > 10000, length(ranking_ajustado) > 10000)

# nota: los valores positivos favorecen asma y los negativos favorecen controles

# 2. ejecutar gsea hallmark, go biological process y reactome
# cargar las tres colecciones de msigdb
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
go_bp <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
reactome <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")

preparar_vias <- function(datos) {
  split(datos$ensembl_gene, datos$gs_name) |>
    lapply(function(ids) unique(ids[!is.na(ids) & ids != ""]))
}

colecciones <- list(
  Hallmark = preparar_vias(hallmark),
  GO_BP = preparar_vias(go_bp),
  Reactome = preparar_vias(reactome)
)

# ejecutar gsea multilevel con los mismos parametros
ejecutar_gsea <- function(ranking_genes, colecciones) {
  purrr::imap_dfr(colecciones, function(vias, coleccion) {
    set.seed(123)
    fgsea::fgseaMultilevel(
      pathways = vias,
      stats = ranking_genes,
      minSize = 15,
      maxSize = 500,
      eps = 0
    ) |>
      tibble::as_tibble() |>
      dplyr::mutate(collection = coleccion)
  }) |>
    dplyr::arrange(collection, padj)
}

gsea_resultados <- ejecutar_gsea(ranking, colecciones)

# resumir el enriquecimiento por coleccion
resumen_gsea <- gsea_resultados |>
  dplyr::group_by(collection) |>
  dplyr::summarise(
    tested_pathways = dplyr::n(),
    significant_fdr05 = sum(padj < 0.05, na.rm = TRUE),
    enriched_asthma = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
    enriched_control = sum(padj < 0.05 & NES < 0, na.rm = TRUE),
    .groups = "drop"
  )

print(resumen_gsea, n = Inf)

# guardar los resultados con los genes leading-edge
gsea_export <- gsea_resultados |>
  dplyr::mutate(leadingEdge = vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1)))

guardar_tabla(gsea_export, "01_gsea_all_collections_n31.csv")
guardar_tabla(resumen_gsea, "02_gsea_collection_summary.csv")
saveRDS(gsea_resultados, "results/gsea/gsea_all_collections_n31.rds")

# 3. visualizar las vias enriquecidas
# seleccionar las vias hallmark significativas
datos_hallmark <- gsea_resultados |>
  dplyr::filter(collection == "Hallmark", !is.na(padj), padj < 0.05) |>
  dplyr::mutate(
    pathway_label = stringr::str_replace_all(stringr::str_remove(pathway, "^HALLMARK_"), "_", " "),
    direction = if_else(NES > 0, "Enriched in Asthma", "Enriched in Control")
  )

# visualizar la direccion y magnitud del enriquecimiento
if (nrow(datos_hallmark) > 0) {
  p_hallmark <- ggplot(datos_hallmark, aes(NES, forcats::fct_reorder(pathway_label, NES), fill = direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey50") +
    scale_fill_manual(values = c("Enriched in Asthma" = "#C76C59", "Enriched in Control" = "#315C96")) +
    labs(
      title = "Hallmark pathway enrichment in asthma",
      subtitle = "Ranked DESeq2 Wald statistics | n = 31 | FDR < 0.05",
      x = "Normalized enrichment score (NES)",
      y = NULL,
      fill = "Enrichment direction",
      caption = "Positive NES: enrichment toward genes upregulated in asthma. Negative NES: enrichment toward genes upregulated in controls."
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom")
  
  guardar_figura(p_hallmark, "01_hallmark_significant_pathways", 11, max(6, 0.35 * nrow(datos_hallmark)))
}

# seleccionar los principales procesos go y reactome
datos_procesos <- gsea_resultados |>
  dplyr::filter(collection %in% c("GO_BP", "Reactome"), !is.na(padj), padj < 0.05) |>
  dplyr::group_by(collection) |>
  dplyr::slice_min(padj, n = 12, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    pathway_label = stringr::str_remove(pathway, "^(GOBP_|REACTOME_)"),
    pathway_label = stringr::str_wrap(stringr::str_replace_all(pathway_label, "_", " "), width = 37),
    direction = if_else(NES > 0, "Asthma", "Control")
  )

if (nrow(datos_procesos) > 0) {
  p_procesos <- ggplot(datos_procesos, aes(NES, forcats::fct_reorder(pathway_label, NES), fill = direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey50") +
    facet_wrap(~collection, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = colores) +
    labs(
      title = "Biological processes enriched in asthma and controls",
      subtitle = "Top significant GO Biological Process and Reactome pathways | FDR < 0.05",
      x = "Normalized enrichment score (NES)",
      y = NULL,
      fill = "Enrichment direction",
      caption = "Pathways are ranked by adjusted p-value within each collection. Positive NES indicates asthma-associated enrichment; negative NES indicates control-associated enrichment."
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"))
  
  guardar_figura(p_procesos, "02_go_reactome_enriched_pathways", 15, 8)
}

# visualizar curvas de enriquecimiento de vias inflamatorias
vias_interes <- c(
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING"
)

for (via in vias_interes) {
  if (!via %in% names(colecciones$Hallmark)) next
  
  nombre <- stringr::str_replace_all(stringr::str_remove(via, "^HALLMARK_"), "_", " ")
  
  p_enrichment <- fgsea::plotEnrichment(colecciones$Hallmark[[via]], ranking) +
    labs(
      title = nombre,
      subtitle = "Hallmark gene set | Asthma vs Control | n = 31",
      x = "Genes ranked by DESeq2 Wald statistic (Asthma to Control)",
      y = "Running enrichment score",
      caption = "The curve shows the cumulative enrichment of pathway genes across the ranked transcriptome."
    ) +
    theme_classic(base_size = 12)
  
  guardar_figura(p_enrichment, paste0("03_", tolower(via)), 9, 5.5)
}

# 4. evaluar la evidencia de las vias epiteliales
# seleccionar los procesos relacionados con la pregunta biologica
patron_epitelial <- "EPITHEL|JUNCTION|ADHESION|MUCUS|MUCIN|CILI|KERATIN|SECRETION|INTERFERON|CYTOPLASMIC_TRANSLATION"

vias_epiteliales <- gsea_resultados |>
  dplyr::filter(stringr::str_detect(pathway, patron_epitelial)) |>
  dplyr::select(collection, pathway, size, NES, pval, padj) |>
  dplyr::arrange(collection, padj)

guardar_tabla(vias_epiteliales, "03_epithelial_and_inflammatory_pathways.csv")

# extraer los genes principales de las vias significativas
leading_edge <- gsea_resultados |>
  dplyr::filter(!is.na(padj), padj < 0.05) |>
  dplyr::select(collection, pathway, NES, padj, leadingEdge) |>
  tidyr::unnest_longer(leadingEdge, values_to = "gene_id")

# anotar los genes mediante org.hs.eg.db
ids_leading <- unique(leading_edge$gene_id)
simbolos_leading <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = ids_leading,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

leading_edge <- leading_edge |>
  dplyr::mutate(gene_symbol = unname(simbolos_leading[gene_id])) |>
  dplyr::left_join(tibble(gene_id = names(ranking), wald_stat = unname(ranking)), by = "gene_id")

guardar_tabla(leading_edge, "04_significant_pathway_leading_edge_genes.csv")

# reducir la redundancia de los procesos go significativos
go_significativos <- gsea_resultados |>
  dplyr::filter(collection == "GO_BP", !is.na(padj), padj < 0.05)

if (nrow(go_significativos) > 0) {
  set.seed(123)
  
  go_colapsados <- fgsea::collapsePathways(
    fgseaRes = data.table::as.data.table(go_significativos),
    pathways = colecciones$GO_BP,
    stats = ranking,
    pval.threshold = 0.05,
    nperm = 1000
  )
  
  go_redundancia <- go_significativos |>
    dplyr::mutate(
      main_pathway = pathway %in% go_colapsados$mainPathways,
      parent_pathway = unname(go_colapsados$parentPathways[pathway])
    ) |>
    dplyr::select(pathway, size, NES, padj, main_pathway, parent_pathway) |>
    dplyr::arrange(dplyr::desc(main_pathway), padj)
  
  guardar_tabla(go_redundancia, "05_go_bp_redundancy_summary.csv")
}

# 5. evaluar la robustez de gsea
# comparar el modelo original con el ajuste por edad y sexo
gsea_ajustado <- ejecutar_gsea(ranking_ajustado, colecciones)

comparacion_modelos <- gsea_resultados |>
  dplyr::select(collection, pathway, NES_original = NES, padj_original = padj) |>
  dplyr::left_join(
    gsea_ajustado |>
      dplyr::select(collection, pathway, NES_adjusted = NES, padj_adjusted = padj),
    by = c("collection", "pathway")
  ) |>
  dplyr::mutate(same_direction = sign(NES_original) == sign(NES_adjusted))

guardar_tabla(comparacion_modelos, "06_gsea_age_sex_sensitivity.csv")

# evaluar la influencia conjunta de las dos muestras atipicas
muestras_atipicas <- c("SRR19020907", "SRR19020966")
stopifnot(all(muestras_atipicas %in% colnames(dds)))

dds_n29 <- dds[, !colnames(dds) %in% muestras_atipicas]
dds_n29 <- DESeq2::DESeq(dds_n29, minReplicatesForReplace = Inf, quiet = TRUE)

ranking_n29 <- crear_ranking(dds_n29)
gsea_n29 <- ejecutar_gsea(ranking_n29, colecciones)

comparacion_outliers <- gsea_resultados |>
  dplyr::select(collection, pathway, NES_n31 = NES, padj_n31 = padj) |>
  dplyr::left_join(
    gsea_n29 |>
      dplyr::select(collection, pathway, NES_n29 = NES, padj_n29 = padj),
    by = c("collection", "pathway")
  ) |>
  dplyr::mutate(same_direction = sign(NES_n31) == sign(NES_n29))

guardar_tabla(comparacion_outliers, "07_gsea_n29_outlier_sensitivity.csv")

# comparar los principales procesos entre modelos
vias_revision <- c(
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_APICAL_JUNCTION",
  "GOBP_KERATINIZATION",
  "GOBP_INTRACILIARY_TRANSPORT",
  "GOBP_CYTOPLASMIC_TRANSLATION",
  "REACTOME_CILIUM_ASSEMBLY",
  "REACTOME_KERATINIZATION"
)

resumen_robustez <- comparacion_modelos |>
  dplyr::left_join(
    comparacion_outliers |>
      dplyr::select(collection, pathway, NES_n29, padj_n29),
    by = c("collection", "pathway")
  ) |>
  dplyr::filter(pathway %in% vias_revision) |>
  dplyr::arrange(collection, pathway)

print(resumen_robustez, n = Inf)
guardar_tabla(resumen_robustez, "08_key_pathway_robustness.csv")

# visualizar la estabilidad de las vias seleccionadas
datos_robustez <- resumen_robustez |>
  dplyr::select(collection, pathway, NES_original, NES_adjusted, NES_n29) |>
  tidyr::pivot_longer(
    starts_with("NES_"),
    names_to = "model",
    values_to = "NES"
  ) |>
  dplyr::mutate(
    model = factor(model, levels = c("NES_original", "NES_adjusted", "NES_n29"), labels = c("Original n = 31", "Age/sex adjusted n = 31", "Without atypical samples n = 29")),
    pathway_label = stringr::str_remove(pathway, "^(HALLMARK_|GOBP_|REACTOME_)"),
    pathway_label = stringr::str_wrap(stringr::str_replace_all(pathway_label, "_", " "), width = 30)
  )

p_robustez <- ggplot(datos_robustez, aes(model, NES, group = pathway_label, color = pathway_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.4) +
  facet_wrap(~collection, scales = "free_y") +
  labs(title = "Sensitivity of pathway enrichment to model adjustment and sample exclusion",
    subtitle = "Selected Hallmark, GO and Reactome pathways",
    x = "Analysis scenario",
    y = "Normalized enrichment score (NES)",
    color = "Pathway",
    caption = "NES values describe enrichment direction and magnitude. Statistical significance is provided in the accompanying results table."
  ) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

guardar_figura(p_robustez, "04_pathway_enrichment_robustness", 15, 8)

# 6. explorar las firmas de expresion asociadas con tipos celulares
# utilizar expresion vst de las mismas 31 muestras
matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))
matriz_z <- t(scale(t(matriz_vst)))
matriz_z <- matriz_z[apply(matriz_z, 1, function(x) all(is.finite(x))), , drop = FALSE]

# anotar genes y seleccionar una entrada representativa por simbolo
ids_ensembl <- sub("\\..*$", "", rownames(matriz_z))
simbolos <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = unique(ids_ensembl),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

anotacion <- tibble(
  gene_id = rownames(matriz_z),
  gene_symbol = unname(simbolos[ids_ensembl]),
  mean_vst = rowMeans(matriz_vst[rownames(matriz_z), , drop = FALSE])
) |>
  dplyr::filter(!is.na(gene_symbol)) |>
  dplyr::group_by(gene_symbol) |>
  dplyr::slice_max(mean_vst, n = 1, with_ties = FALSE) |>
  dplyr::ungroup()

# fijar el identificador previamente revisado de ptprc
anotacion <- anotacion |> dplyr::filter(gene_symbol != "PTPRC")
stopifnot("ENSG00000081237" %in% rownames(matriz_z))
anotacion <- dplyr::bind_rows(
  anotacion,
  tibble(gene_id = "ENSG00000081237", gene_symbol = "PTPRC", mean_vst = mean(matriz_vst["ENSG00000081237", ]))
)

# definir firmas exploratorias de expresion
marcadores <- list(
  Ciliated = c("FOXJ1", "DNAH5", "TPPP3"),
  Basal = c("KRT5", "TP63"),
  Secretory = c("SCGB1A1", "MUC5AC"),
  Immune = c("PTPRC")
)

tabla_marcadores <- tibble(
  signature = rep(names(marcadores), lengths(marcadores)),
  gene_symbol = unlist(marcadores, use.names = FALSE)
) |>
  dplyr::left_join(anotacion |> dplyr::select(gene_symbol, gene_id), by = "gene_symbol")

print(tabla_marcadores, n = Inf)
guardar_tabla(tabla_marcadores, "09_cell_signature_marker_coverage.csv")

# calcular la expresion media estandarizada de los marcadores
scores_celulares <- purrr::imap_dfr(marcadores, function(genes, firma) {
  ids <- tabla_marcadores |>
    dplyr::filter(signature == firma, !is.na(gene_id)) |>
    dplyr::pull(gene_id)
  
  tibble(
    sample = colnames(matriz_z),
    signature = firma,
    score = if (length(ids) > 0) colMeans(matriz_z[ids, , drop = FALSE]) else NA_real_,
    n_markers = length(ids)
  )
})

metadatos <- as.data.frame(SummarizedExperiment::colData(dds)) |>
  tibble::rownames_to_column("sample") |>
  dplyr::select(sample, rnaseq_group, recruitment_source)

scores_celulares <- scores_celulares |>
  dplyr::left_join(metadatos, by = "sample") |>
  dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")))

# evaluar asociaciones ajustadas por cohorte
modelos_celulares <- scores_celulares |>
  dplyr::filter(is.finite(score)) |>
  dplyr::group_by(signature) |>
  dplyr::group_modify(~{
    modelo <- lm(score ~ recruitment_source + rnaseq_group, data = .x)
    broom::tidy(modelo) |>
      dplyr::filter(term == "rnaseq_groupAsthma") |>
      dplyr::select(estimate, std.error, p.value)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(padj = p.adjust(p.value, method = "BH"))

print(modelos_celulares, n = Inf)
guardar_tabla(scores_celulares, "10_cell_signature_scores.csv")
guardar_tabla(modelos_celulares, "11_cell_signature_associations.csv")

# visualizar las firmas por grupo clinico
p_celulares <- ggplot(scores_celulares, aes(rnaseq_group, score, color = rnaseq_group)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.15) +
  geom_jitter(width = 0.12, height = 0, size = 2) +
  facet_wrap(~signature, scales = "free_y") +
  scale_color_manual(values = colores) +
  labs(title = "Cell-type-associated gene expression signatures",
    subtitle = "Exploratory marker-based scores | 31 participants",
    x = "Clinical group",
    y = "Mean standardized gene expression (VST z-score)",
    caption = "Scores represent relative marker expression, not estimated cell proportions. The immune signature is based on PTPRC alone."
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

guardar_figura(p_celulares, "05_cell_type_expression_signatures", 10, 6)

# 7. relacionar las firmas celulares con los procesos biologicos
# seleccionar cinco procesos biologicos relevantes
vias_correlacion <- list(
  Cilium_assembly = colecciones$Reactome[["REACTOME_CILIUM_ASSEMBLY"]],
  Keratinization = colecciones$GO_BP[["GOBP_KERATINIZATION"]],
  Regulation_of_secretion = colecciones$GO_BP[["GOBP_REGULATION_OF_SECRETION"]],
  Interferon_gamma = colecciones$Hallmark[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]],
  TNFA_NFKB = colecciones$Hallmark[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]]
)

# evitar el solapamiento de los marcadores en los puntajes
ids_marcadores <- unique(stats::na.omit(tabla_marcadores$gene_id))

scores_pathways <- purrr::imap_dfr(vias_correlacion, function(ids, proceso) {
  stopifnot(!is.null(ids))
  genes <- setdiff(intersect(ids, rownames(matriz_z)), ids_marcadores)
  stopifnot(length(genes) >= 10)
  
  tibble(
    sample = colnames(matriz_z),
    pathway = proceso,
    pathway_score = colMeans(matriz_z[genes, , drop = FALSE]),
    n_genes = length(genes)
  )
})

# combinar firmas y procesos por participante
datos_correlacion <- scores_celulares |>
  dplyr::inner_join(scores_pathways, by = "sample", relationship = "many-to-many")

# calcular correlaciones de spearman tras ajustar por grupo y cohorte
calcular_correlaciones <- function(datos) {
  datos |>
    dplyr::group_by(signature, pathway) |>
    dplyr::group_modify(~{
      resid_celular <- resid(lm(score ~ recruitment_source + rnaseq_group, data = .x))
      resid_pathway <- resid(lm(pathway_score ~ recruitment_source + rnaseq_group, data = .x))
      prueba <- cor.test(resid_celular, resid_pathway, method = "spearman", exact = FALSE)
      
      tibble(n = nrow(.x), rho = unname(prueba$estimate), pvalue = prueba$p.value)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))
}

correlaciones <- calcular_correlaciones(datos_correlacion)

# repetir la correlacion sin las dos muestras atipicas
correlaciones_n29 <- calcular_correlaciones(
  datos_correlacion |>
    dplyr::filter(!sample %in% muestras_atipicas)
)

comparacion_cor <- correlaciones |>
  dplyr::left_join(
    correlaciones_n29 |>
      dplyr::rename(rho_n29 = rho, padj_n29 = padj, n_n29 = n),
    by = c("signature", "pathway")
  ) |>
  dplyr::mutate(same_direction = sign(rho) == sign(rho_n29))

guardar_tabla(comparacion_cor, "12_cell_pathway_correlation_sensitivity.csv")

# visualizar las correlaciones ajustadas
p_correlaciones <- ggplot(correlaciones, aes(signature, pathway, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f%s", rho, if_else(padj < 0.05, "*", ""))), size = 4) +
  scale_fill_gradient2(low = "#315C96", mid = "white", high = "#C76C59", midpoint = 0, limits = c(-1, 1)) +
  labs(
    title = "Cell-associated signatures and biological pathway scores",
    subtitle = "Exploratory Spearman correlations of cohort- and group-adjusted residuals",
    x = "Cell-associated expression signature",
    y = "Biological pathway expression score",
    fill = "Spearman rho",
    caption = "Positive rho indicates concordant expression scores. Asterisks indicate BH-adjusted FDR < 0.05 across 20 comparisons. Scores do not represent cell abundance."
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank())

guardar_figura(p_correlaciones, "06_cell_signature_pathway_correlations", 11, 6)

# 8. resumir los resultados y documentar reproducibilidad
# resumir las tres colecciones y sus modelos de sensibilidad
resumen_final <- tibble(
  model = c("Original n31", "Age/sex adjusted n31", "Without atypical samples n29"),
  significant_hallmark = c(
    sum(gsea_resultados$collection == "Hallmark" & gsea_resultados$padj < 0.05, na.rm = TRUE),
    sum(gsea_ajustado$collection == "Hallmark" & gsea_ajustado$padj < 0.05, na.rm = TRUE),
    sum(gsea_n29$collection == "Hallmark" & gsea_n29$padj < 0.05, na.rm = TRUE)
  ),
  significant_go = c(
    sum(gsea_resultados$collection == "GO_BP" & gsea_resultados$padj < 0.05, na.rm = TRUE),
    sum(gsea_ajustado$collection == "GO_BP" & gsea_ajustado$padj < 0.05, na.rm = TRUE),
    sum(gsea_n29$collection == "GO_BP" & gsea_n29$padj < 0.05, na.rm = TRUE)
  ),
  significant_reactome = c(
    sum(gsea_resultados$collection == "Reactome" & gsea_resultados$padj < 0.05, na.rm = TRUE),
    sum(gsea_ajustado$collection == "Reactome" & gsea_ajustado$padj < 0.05, na.rm = TRUE),
    sum(gsea_n29$collection == "Reactome" & gsea_n29$padj < 0.05, na.rm = TRUE)
  )
)

print(resumen_final, n = Inf)
guardar_tabla(resumen_final, "13_gsea_final_model_summary.csv")

# registrar versiones y parametros principales
writeLines(
  c(
    paste("R:", getRversion()),
    paste("DESeq2:", packageVersion("DESeq2")),
    paste("fgsea:", packageVersion("fgsea")),
    paste("msigdbr:", packageVersion("msigdbr")),
    paste("MSigDB:", paste(unique(hallmark$db_version), collapse = ", ")),
    "Ranking: DESeq2 Wald statistic (Asthma vs Control)",
    "Gene sets: Hallmark, GO Biological Process, Reactome",
    "fgsea: multilevel, minSize = 15, maxSize = 500, eps = 0",
    "Primary model: recruitment cohort + asthma",
    "Sensitivity models: age/sex adjustment and exclusion of two atypical samples"
  ),
  file.path(tabdir, "14_gsea_methods_and_versions.txt")
)

writeLines(capture.output(sessionInfo()), file.path(tabdir, "15_session_info.txt"))

 
# 18. explorar las vias epiteliales en go y reactome

gsea_epitelio <- read.csv("results/gsea/tables/01_gsea_all_collections_n31.csv", check.names = FALSE)

vias_epiteliales <- gsea_epitelio |>
  dplyr::filter(
    collection %in% c("GO_BP", "Reactome"),
    grepl("KERATIN|CILI|MICROTUBULE|JUNCTION|EPITHELIAL", pathway, ignore.case = TRUE),
    !is.na(padj),
    padj < 0.05
  ) |>
  dplyr::mutate(
    direction = dplyr::if_else(NES > 0, "Enriched in Asthma", "Enriched in Control"),
    pathway_name = gsub("_", " ", sub("^(GOBP_|REACTOME_)", "", pathway)),
    collection = dplyr::recode(collection, GO_BP = "GO Biological Process"),
    pathway_label = paste0(
      stringr::str_to_sentence(stringr::str_to_lower(pathway_name)),
      " (", dplyr::if_else(collection == "Reactome", "Reactome", "GO"), ")"
    ),
    pathway_label = forcats::fct_reorder(pathway_label, NES)
  ) |>
  dplyr::arrange(padj)

stopifnot(nrow(vias_epiteliales) == 7)

# guardar la tabla
dir.create("results/gsea/tables", recursive = TRUE, showWarnings = FALSE)

write.csv(
  vias_epiteliales |> dplyr::select(-pathway_label),
  "results/gsea/tables/14_epithelial_related_pathway_enrichment_n31.csv",
  row.names = FALSE
)

# generar la figura
p_epitelio <- ggplot2::ggplot(
  vias_epiteliales,
  ggplot2::aes(x = NES, y = pathway_label, color = direction)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  ggplot2::geom_segment(
    ggplot2::aes(x = 0, xend = NES, yend = pathway_label),
    linewidth = 1.1
  ) +
  ggplot2::geom_point(size = 3.5) +
  ggplot2::scale_color_manual(
    values = c("Enriched in Asthma" = "#315C96",
               "Enriched in Control" = "#C76C59")
  ) +
  ggplot2::labs(
    title = "Epithelial-related pathway enrichment in asthma",
    subtitle = "GO Biological Process and Reactome | n = 31 | FDR < 0.05",
    x = "Normalized enrichment score (NES)",
    y = NULL,
    color = "Enrichment direction",
    caption = "Exploratory keyword-based selection from genome-wide GSEA results. Positive NES: Asthma; negative NES: Control."
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.y = ggplot2::element_text(size = 10)
  )

# guardar png y pdf localmente antes de copiar a onedrive
dir.create("results/gsea/figures", recursive = TRUE, showWarnings = FALSE)

temporal <- tempfile(pattern = "gsea_")
dir.create(temporal)

for (extension in c("png", "pdf")) {
  local <- file.path(temporal, paste0("07_epithelial_related_pathway_enrichment_n31.", extension))
  destino <- file.path("results/gsea/figures", basename(local))

  if (extension == "png") {
    ggplot2::ggsave(local, p_epitelio, width = 12, height = 6, dpi = 300, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(local, p_epitelio, width = 12, height = 6, device = grDevices::cairo_pdf, bg = "white")
  }

  stopifnot(file.copy(local, destino, overwrite = TRUE), file.size(destino) > 0)
}

unlink(temporal, recursive = TRUE)
 
