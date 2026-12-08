# 1. preparar el entorno y los rankings de rnaseq
library(tidyverse)
library(DESeq2)
library(msigdbr)
library(fgsea)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/gene_expression"
tabdir <- "results/gsea/tables"
figdir <- "results/gsea/figures"

dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# definir los colores y las funciones de exportacion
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

guardar_tabla_jpg <- function(datos, nombre, titulo = NULL, ancho = 12, alto = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}

# cargar los metadatos y el modelo principal
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE) |>
  dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex))

dds <- readRDS(file.path(outdir, "dds_fitted_primary_n29.rds"))

# cargar los resultados anotados de los tres modelos
tabla_base <- readr::read_csv(file.path(outdir, "06_deseq2_primary_n29.csv"), show_col_types = FALSE)
tabla_bal <- readr::read_csv(file.path(outdir, "07_deseq2_bal_adjusted_n29.csv"), show_col_types = FALSE)
tabla_edad_sexo <- readr::read_csv(file.path(outdir, "08_deseq2_age_sex_adjusted_n29.csv"), show_col_types = FALSE)
genes_persistentes <- readr::read_csv(file.path(outdir, "26_significant_genes_all_models_n29.csv"), show_col_types = FALSE)

resultados_modelos <- list("Primary model" = tabla_base, "BAL-adjusted model" = tabla_bal, "Age/sex-adjusted model" = tabla_edad_sexo)

# verificar la correspondencia de las muestras y los genes
stopifnot(nrow(manifest) == 29, ncol(dds) == 29, identical(manifest$srr, colnames(dds)))
stopifnot(setequal(rownames(dds), tabla_base$gene_id), setequal(tabla_base$gene_id, tabla_bal$gene_id), setequal(tabla_base$gene_id, tabla_edad_sexo$gene_id))
stopifnot(!any(manifest$srr %in% c("SRR19020907", "SRR19020966")))
stopifnot(!anyNA(manifest[, c("rnaseq_group", "recruitment_source", "age", "sex", "bal_eos_pct")]))

# preparar la anotacion y seleccionar identificadores representativos
# seleccionar los identificadores independientemente de la significancia
anotacion_rnaseq <- tabla_base |>
  dplyr::select(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id, baseMean) |>
  dplyr::filter(!is.na(ensembl_id), ensembl_id != "") |>
  dplyr::arrange(dplyr::desc(baseMean), gene_id) |>
  dplyr::distinct(ensembl_id, .keep_all = TRUE)

# identificar genes con estadisticas validas en cada modelo
genes_validos <- lapply(resultados_modelos, function(datos) {
  datos |>
    dplyr::filter(is.finite(stat), !is.na(pvalue)) |>
    dplyr::pull(gene_id)
})

# utilizar el mismo universo de genes en los tres rankings
genes_comunes <- Reduce(intersect, genes_validos)
anotacion_ranking <- anotacion_rnaseq |>
  dplyr::filter(gene_id %in% genes_comunes)

# utilizar la estadistica de wald con su direccion original
crear_ranking <- function(datos) {
  ranking_df <- anotacion_ranking |>
    dplyr::select(gene_id, ensembl_id) |>
    dplyr::inner_join(datos |> dplyr::select(gene_id, stat), by = "gene_id", relationship = "one-to-one") |>
    dplyr::arrange(dplyr::desc(stat), ensembl_id)
  
  stats::setNames(ranking_df$stat, ranking_df$ensembl_id)
}

rankings <- lapply(resultados_modelos, crear_ranking)

stopifnot(all(vapply(rankings, function(x) all(is.finite(x)) && !anyDuplicated(names(x)), logical(1))))
stopifnot(all(vapply(rankings, function(x) setequal(names(x), names(rankings[[1]])), logical(1))))

# documentar los genes disponibles y los empates del ranking
resumen_rankings <- purrr::imap_dfr(rankings, function(ranking, nombre) {
  tibble(model = nombre, n_samples = 29L, prefiltered_genes = nrow(tabla_base), valid_wald_statistics = length(genes_validos[[nombre]]), ranked_genes = length(ranking), positive_statistics = sum(ranking > 0), negative_statistics = sum(ranking < 0), zero_statistics = sum(ranking == 0), tied_statistics_pct = 100 * sum(duplicated(ranking)) / length(ranking))
})

print(resumen_rankings, n = Inf, width = Inf)

tabla_rankings <- purrr::imap_dfr(rankings, function(ranking, nombre) {
  tibble(model = nombre, ensembl_id = names(ranking), wald_stat = unname(ranking), rank = seq_along(ranking))
})

guardar_tabla(resumen_rankings, "01_ranking_summary_n29.csv")
guardar_tabla(tabla_rankings, "02_wald_rankings_n29.csv")
saveRDS(rankings, "results/gsea/wald_rankings_n29.rds")
# nota: incluir genes sin padj por filtrado independiente si su prueba de wald es valida
# nota: los valores positivos favorecen asma y los negativos favorecen controles

# 2. seleccionar y documentar las colecciones de msigdb human
# base de datos: molecular signatures database (msigdb), division humana
# organismo: homo sapiens
# fuente: https://www.gsea-msigdb.org/gsea/msigdb/human/collection_details.jsp

# analisis funcional principal
# H - Hallmark: identificar los principales cambios biologicos y reducir la redundancia
# C5 - GO:BP: caracterizar procesos biologicos especificos del epitelio bronquial
# C2 - Reactome: identificar vias de senalizacion y mecanismos moleculares

# analisis funcional exploratorio
# C7 - ImmuneSigDB: investigar las respuestas inmunologicas y la inflamacion
# C8 - Cell type signatures: explorar cambios de expresion asociados con tipos celulares

# cargar las cinco colecciones seleccionadas
hallmark <- msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")
go_bp <- msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
reactome <- msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
immune <- msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "C7", subcollection = "IMMUNESIGDB")
cell_type <- msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "C8")

# documentar la motivacion biologica de cada coleccion
seleccion_colecciones <- tibble::tribble(
  ~collection, ~collection_code, ~subcollection, ~analysis_level, ~biological_objective,
  "Hallmark", "H", "Hallmark", "Primary", "Broad biological alterations with reduced gene set redundancy",
  "GO_BP", "C5", "GO:BP", "Primary", "Specific biological processes and bronchial epithelial function",
  "Reactome", "C2", "CP:REACTOME", "Primary", "Molecular mechanisms and signaling pathways",
  "ImmuneSigDB", "C7", "IMMUNESIGDB", "Exploratory", "Immunological responses and inflammatory processes",
  "Cell_type", "C8", "Cell type signatures", "Exploratory", "Cell-type-associated transcriptional alterations"
)

# organizar las colecciones y sus anotaciones originales
bases_msigdb <- list(Hallmark = hallmark, GO_BP = go_bp, Reactome = reactome, ImmuneSigDB = immune, Cell_type = cell_type)

msigdb_seleccion <- purrr::imap_dfr(bases_msigdb, function(datos, nombre) {
  datos |> dplyr::mutate(collection = nombre)
})

stopifnot(dplyr::n_distinct(msigdb_seleccion$db_version) == 1)

# registrar la version y el numero de conjuntos disponibles
resumen_colecciones <- msigdb_seleccion |>
  dplyr::group_by(collection, db_version) |>
  dplyr::summarise(available_gene_sets = dplyr::n_distinct(gs_name), unique_ensembl_genes = dplyr::n_distinct(ensembl_gene[!is.na(ensembl_gene) & ensembl_gene != ""]), .groups = "drop") |>
  dplyr::left_join(seleccion_colecciones, by = "collection", relationship = "one-to-one") |>
  dplyr::mutate(database = "Human Molecular Signatures Database (MSigDB)", species = "Homo sapiens", source = "https://www.gsea-msigdb.org/gsea/msigdb/human/collection_details.jsp") |>
  dplyr::arrange(match(collection, names(bases_msigdb)))

print(resumen_colecciones, n = Inf, width = Inf)
guardar_tabla(resumen_colecciones, "03_msigdb_collection_summary.csv")

# conservar la descripcion y la procedencia de los conjuntos de genes
anotacion_vias <- msigdb_seleccion |>
  dplyr::select(collection, pathway = gs_name, dplyr::any_of(c("gs_id", "gs_description", "gs_pmid", "gs_geoid", "gs_exact_source", "gs_url", "gs_source_species", "db_version"))) |>
  dplyr::distinct(collection, pathway, .keep_all = TRUE)

guardar_tabla(anotacion_vias, "04_msigdb_gene_set_annotations.csv")

# preparar los conjuntos de genes mediante identificadores ensembl
preparar_vias <- function(datos) {
  split(datos$ensembl_gene, datos$gs_name) |>
    lapply(function(ids) unique(ids[!is.na(ids) & ids != ""]))
}

colecciones <- lapply(bases_msigdb, preparar_vias)

# determinar la cobertura de los conjuntos en el universo de rnaseq
min_genes <- 15
max_genes <- 500

cobertura_vias <- purrr::imap_dfr(colecciones, function(vias, nombre) {
  tibble(collection = nombre, pathway = names(vias), database_size = lengths(vias), overlap_size = vapply(vias, function(ids) length(intersect(ids, names(rankings[[1]]))), integer(1)))
}) |>
  dplyr::mutate(eligible = overlap_size >= min_genes & overlap_size <= max_genes)

resumen_cobertura <- cobertura_vias |>
  dplyr::group_by(collection) |>
  dplyr::summarise(available_gene_sets = dplyr::n(), eligible_gene_sets = sum(eligible), below_minimum_size = sum(overlap_size < min_genes), above_maximum_size = sum(overlap_size > max_genes), .groups = "drop")

print(resumen_cobertura, n = Inf, width = Inf)

guardar_tabla(cobertura_vias, "05_gene_set_coverage_n29.csv")
guardar_tabla(resumen_cobertura, "06_gene_set_coverage_summary_n29.csv")

# conservar las colecciones utilizadas para reproducibilidad
saveRDS(colecciones, "results/gsea/msigdb_gene_sets.rds")
# nota: las colecciones pueden compartir genes y procesos biologicos
# nota: c7 y c8 se interpretan como analisis exploratorios

# 3. ejecutar gsea en los tres modelos
# utilizar los mismos parametros y la correccion bh por coleccion y modelo
ejecutar_gsea <- function(ranking_genes, nombre_modelo) {
  purrr::imap_dfr(colecciones, function(vias, nombre_coleccion) {
    set.seed(123)
    
    fgsea::fgseaMultilevel(pathways = vias, stats = ranking_genes, minSize = min_genes, maxSize = max_genes, eps = 0, nproc = 1) |>
      tibble::as_tibble() |>
      dplyr::mutate(model = nombre_modelo, collection = nombre_coleccion)
  })
}

gsea_resultados <- purrr::imap_dfr(rankings, ejecutar_gsea) |>
  dplyr::mutate(model = factor(model, levels = names(rankings)), collection = factor(collection, levels = names(colecciones)), direction = dplyr::case_when(NES > 0 ~ "Asthma", NES < 0 ~ "Control", TRUE ~ "Undefined")) |>
  dplyr::arrange(model, collection, padj)

# conservar los resultados completos y los genes leading-edge
saveRDS(gsea_resultados, "results/gsea/gsea_all_models_n29.rds")

gsea_export <- gsea_resultados |>
  dplyr::mutate(leadingEdge = vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1)))

gsea_significativos <- gsea_export |>
  dplyr::filter(!is.na(padj), padj < 0.05)

# resumir el enriquecimiento por coleccion y modelo
resumen_gsea <- gsea_resultados |>
  dplyr::group_by(model, collection) |>
  dplyr::summarise(tested_gene_sets = dplyr::n(), valid_pvalues = sum(!is.na(pval)), valid_fdr = sum(!is.na(padj)), significant_fdr05 = sum(padj < 0.05, na.rm = TRUE), enriched_asthma = sum(padj < 0.05 & NES > 0, na.rm = TRUE), enriched_control = sum(padj < 0.05 & NES < 0, na.rm = TRUE), .groups = "drop")

print(resumen_gsea, n = Inf, width = Inf)

guardar_tabla(gsea_export, "07_gsea_all_models_n29.csv")
guardar_tabla(gsea_significativos, "08_gsea_significant_gene_sets_n29.csv")
guardar_tabla(resumen_gsea, "09_gsea_collection_model_summary_n29.csv")
# nota: nes positivo indica enriquecimiento hacia asma
# nota: nes negativo indica enriquecimiento hacia controles
# nota: el enriquecimiento no demuestra activacion funcional directa de una via

# 4. visualizar las vias biologicas enriquecidas
# definir una funcion para nombres legibles
limpiar_nombre <- function(x) {
  x |>
    stringr::str_remove("^(HALLMARK_|GOBP_|REACTOME_)") |>
    stringr::str_replace_all("_", " ") |>
    stringr::str_to_lower() |>
    stringr::str_to_sentence()
}

# visualizar el numero de conjuntos significativos
datos_resumen <- resumen_gsea |>
  tidyr::pivot_longer(c(enriched_asthma, enriched_control), names_to = "direction", values_to = "n_gene_sets") |>
  dplyr::mutate(direction = dplyr::recode(direction, enriched_asthma = "Asthma", enriched_control = "Control"))

p_resumen <- ggplot(datos_resumen, aes(collection, n_gene_sets, fill = direction)) +
  geom_col(width = 0.7) +
  facet_wrap(~model, nrow = 1) +
  scale_fill_manual(values = colores) +
  labs(title = "Significant gene set enrichment across statistical models", subtitle = "MSigDB Human collections | FDR < 0.05 | n = 29", x = "MSigDB collection", y = "Number of significant gene sets", fill = "Enrichment direction", caption = "BH correction was performed separately within each collection and statistical model.") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

print(p_resumen)
guardar_figura(p_resumen, "01_gsea_collection_summary_n29", 14, 6)

# definir una funcion para visualizar los conjuntos principales
crear_dotplot <- function(datos, titulo, subtitulo) {
  datos_plot <- datos |>
    dplyr::mutate(pathway_label = stringr::str_wrap(limpiar_nombre(pathway), width = 48), pathway_label = forcats::fct_reorder(pathway_label, NES), significance_score = -log10(pmax(padj, .Machine$double.xmin)))
  
  ggplot(datos_plot, aes(NES, pathway_label, color = direction, size = significance_score)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
    geom_point(alpha = 0.85) +
    scale_color_manual(values = colores) +
    scale_size_continuous(range = c(2.5, 7)) +
    labs(title = titulo, subtitle = subtitulo, x = "Normalized enrichment score (NES)", y = NULL, color = "Enrichment direction", size = "-log10(FDR)", caption = "Positive NES: asthma-associated enrichment. Negative NES: control-associated enrichment.") +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom", legend.box = "vertical", plot.title = element_text(face = "bold"))
}

# seleccionar hasta diez conjuntos significativos por direccion
top_vias <- gsea_resultados |>
  dplyr::filter(!is.na(padj), padj < 0.05, is.finite(NES), direction %in% c("Asthma", "Control")) |>
  dplyr::group_by(model, collection, direction) |>
  dplyr::slice_min(padj, n = 10, with_ties = FALSE) |>
  dplyr::ungroup()

guardar_tabla(top_vias |> dplyr::select(-leadingEdge), "10_top_enriched_gene_sets_n29.csv")

# definir los nombres de las colecciones para las figuras
nombres_colecciones <- c(
  Hallmark = "Hallmark",
  GO_BP = "GO Biological Process",
  Reactome = "Reactome",
  ImmuneSigDB = "ImmuneSigDB",
  Cell_type = "Cell-type signature"
)

# generar una figura por coleccion del modelo principal
for (nombre_coleccion in names(colecciones)) {
  datos <- top_vias |>
    dplyr::filter(model == "Primary model", collection == nombre_coleccion)
  
  if (nrow(datos) == 0) next
  
  p <- crear_dotplot(datos, paste(dplyr::coalesce(unname(nombres_colecciones[nombre_coleccion]), nombre_coleccion), "gene set enrichment in asthma"), sprintf("Primary model | %s significant gene sets shown | Up to 10 per direction | n = 29", nrow(datos)))
  
  print(p)
  guardar_figura(p, paste0("02_primary_", tolower(nombre_coleccion), "_n29"), 12, max(5, 0.48 * nrow(datos) + 2))
}

# visualizar todos los conjuntos hallmark significativos
datos_hallmark <- gsea_resultados |>
  dplyr::filter(collection == "Hallmark", model == "Primary model", !is.na(padj), padj < 0.05) |>
  dplyr::mutate(pathway_label = forcats::fct_reorder(limpiar_nombre(pathway), NES))

if (nrow(datos_hallmark) > 0) {
  p_hallmark <- ggplot(datos_hallmark, aes(NES, pathway_label, fill = direction)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey60") +
    scale_fill_manual(values = colores) +
    labs(title = "Hallmark pathway enrichment in asthma", subtitle = "Primary model | FDR < 0.05 | n = 29", x = "Normalized enrichment score (NES)", y = NULL, fill = "Enrichment direction") +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  
  print(p_hallmark)
  guardar_figura(p_hallmark, "03_hallmark_all_significant_n29", 11, max(5, 0.38 * nrow(datos_hallmark) + 2))
}

# 5. comparar el enriquecimiento entre modelo
# organizar los resultados para comparar nes y fdr
comparacion_vias <- gsea_resultados |>
  dplyr::select(model, collection, pathway, size, NES, padj) |>
  dplyr::mutate(model = dplyr::recode(as.character(model), "Primary model" = "primary", "BAL-adjusted model" = "bal", "Age/sex-adjusted model" = "age_sex")) |>
  tidyr::pivot_wider(names_from = model, values_from = c(size, NES, padj)) |>
  dplyr::mutate(
    significant_primary = !is.na(padj_primary) & padj_primary < 0.05,
    significant_bal = !is.na(padj_bal) & padj_bal < 0.05,
    significant_age_sex = !is.na(padj_age_sex) & padj_age_sex < 0.05,
    same_direction_bal = sign(NES_primary) == sign(NES_bal),
    same_direction_age_sex = sign(NES_primary) == sign(NES_age_sex),
    persistent_all = significant_primary & significant_bal & significant_age_sex & same_direction_bal & same_direction_age_sex,
    delta_NES_bal = NES_bal - NES_primary,
    delta_NES_age_sex = NES_age_sex - NES_primary
  )

# identificar cambios de significancia y direccion
clasificar_cambios <- function(fdr_base, fdr_ajustado, nes_base, nes_ajustado) {
  dplyr::case_when(
    is.na(fdr_base) | is.na(fdr_ajustado) | !is.finite(nes_base) | !is.finite(nes_ajustado) ~ "FDR unavailable",
    fdr_base < 0.05 & fdr_ajustado < 0.05 & sign(nes_base) != sign(nes_ajustado) ~ "Reversed direction",
    fdr_base < 0.05 & fdr_ajustado < 0.05 ~ "Significant in both",
    fdr_base < 0.05 & fdr_ajustado >= 0.05 ~ "Lost significance",
    fdr_base >= 0.05 & fdr_ajustado < 0.05 ~ "Newly significant",
    TRUE ~ "Not significant in either"
  )
}

comparacion_vias <- comparacion_vias |>
  dplyr::mutate(status_bal = clasificar_cambios(padj_primary, padj_bal, NES_primary, NES_bal), status_age_sex = clasificar_cambios(padj_primary, padj_age_sex, NES_primary, NES_age_sex))

resumen_cambios <- comparacion_vias |>
  dplyr::select(collection, status_bal, status_age_sex) |>
  tidyr::pivot_longer(-collection, names_to = "comparison", values_to = "status") |>
  dplyr::mutate(comparison = dplyr::recode(comparison, status_bal = "BAL adjustment", status_age_sex = "Age/sex adjustment")) |>
  dplyr::count(collection, comparison, status, name = "n_gene_sets")

vias_persistentes <- comparacion_vias |>
  dplyr::filter(persistent_all) |>
  dplyr::arrange(collection, padj_primary)

resumen_robustez <- comparacion_vias |>
  dplyr::group_by(collection) |>
  dplyr::summarise(primary_significant = sum(significant_primary), bal_significant = sum(significant_bal), age_sex_significant = sum(significant_age_sex), persistent_after_bal = sum(significant_primary & significant_bal & same_direction_bal, na.rm = TRUE), persistent_after_age_sex = sum(significant_primary & significant_age_sex & same_direction_age_sex, na.rm = TRUE), persistent_all_models = sum(persistent_all, na.rm = TRUE), spearman_NES_bal = cor(NES_primary, NES_bal, method = "spearman", use = "pairwise.complete.obs"), spearman_NES_age_sex = cor(NES_primary, NES_age_sex, method = "spearman", use = "pairwise.complete.obs"), .groups = "drop")

print(resumen_robustez, n = Inf, width = Inf)

guardar_tabla(comparacion_vias, "11_gsea_three_model_comparison_n29.csv")
guardar_tabla(resumen_cambios, "12_gsea_significance_changes_n29.csv")
guardar_tabla(vias_persistentes, "13_gsea_persistent_gene_sets_n29.csv")
guardar_tabla(resumen_robustez, "14_gsea_robustness_summary_n29.csv")

# visualizar la concordancia de nes entre modelos
datos_concordancia <- dplyr::bind_rows(
  comparacion_vias |> dplyr::transmute(collection, pathway, NES_primary, NES_adjusted = NES_bal, status = status_bal, comparison = "BAL adjustment"),
  comparacion_vias |> dplyr::transmute(collection, pathway, NES_primary, NES_adjusted = NES_age_sex, status = status_age_sex, comparison = "Age/sex adjustment")
) |>
  dplyr::filter(is.finite(NES_primary), is.finite(NES_adjusted))

colores_cambios <- c("FDR unavailable" = "grey85", "Not significant in either" = "grey70", "Lost significance" = "#C76C59", "Newly significant" = "#67A58B", "Significant in both" = "#315C96", "Reversed direction" = "#9870B0")
limite_nes <- max(abs(c(datos_concordancia$NES_primary, datos_concordancia$NES_adjusted)))

p_concordancia <- ggplot(datos_concordancia, aes(NES_primary, NES_adjusted, color = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 1.2, alpha = 0.55) +
  facet_grid(collection ~ comparison) +
  scale_color_manual(values = colores_cambios) +
  coord_equal(xlim = c(-limite_nes, limite_nes), ylim = c(-limite_nes, limite_nes)) +
  labs(title = "Pathway enrichment sensitivity to covariate adjustment", subtitle = "Comparison of normalized enrichment scores across DESeq2 models", x = "Primary model NES", y = "Adjusted model NES", color = "Statistical evidence", caption = "The diagonal indicates unchanged NES. Changes in significance do not necessarily indicate loss of the biological process.") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

print(p_concordancia)
guardar_figura(p_concordancia, "04_gsea_model_concordance_n29", 12, 17)

# comparar los conjuntos hallmark significativos en al menos un modelo
hallmark_comparacion <- comparacion_vias |>
  dplyr::filter(collection == "Hallmark", significant_primary | significant_bal | significant_age_sex)

if (nrow(hallmark_comparacion) > 0) {
  datos_hallmark_modelos <- gsea_resultados |>
    dplyr::filter(collection == "Hallmark", pathway %in% hallmark_comparacion$pathway) |>
    dplyr::mutate(pathway_label = limpiar_nombre(pathway), label = if_else(is.na(padj) | !is.finite(NES), "NA", sprintf("%.2f%s", NES, if_else(padj < 0.05, "*", ""))))
  
  limite_hallmark <- max(abs(datos_hallmark_modelos$NES), na.rm = TRUE)
  
  p_hallmark_modelos <- ggplot(datos_hallmark_modelos, aes(model, pathway_label, fill = NES)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = label), size = 3.7) +
    scale_fill_gradient2(low = colores["Control"], mid = "white", high = colores["Asthma"], midpoint = 0, limits = c(-limite_hallmark, limite_hallmark), na.value = "grey85") +
    labs(title = "Hallmark enrichment across statistical models", subtitle = "Gene sets significant in at least one model | n = 29", x = NULL, y = NULL, fill = "NES", caption = "Asterisks indicate FDR < 0.05 within the corresponding model and collection.") +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "right", plot.title = element_text(face = "bold"))
  
  print(p_hallmark_modelos)
  guardar_figura(p_hallmark_modelos, "05_hallmark_three_model_heatmap_n29", 11, max(5, 0.38 * nrow(hallmark_comparacion) + 2))
}

# 6. caracterizar las vias epiteliales y los genes leading-edg
# seleccionar procesos relacionados con la pregunta biologica
patron_epitelial <- "EPITHEL|JUNCTION|ADHESION|MUCUS|MUCIN|CILI|KERATIN|MICROTUBULE|SECRETION|APICAL"

patron_inflamatorio <- "EOSINOPHIL|INTERLEUKIN|INTERFERON|INFLAMMAT|CYTOKINE|TNFA|NFKB|JAK|STAT|TYPE_2|TH2"

vias_epiteliales <- gsea_resultados |>
  dplyr::filter(collection %in% c("Hallmark", "GO_BP", "Reactome"), stringr::str_detect(pathway, patron_epitelial)) |>
  dplyr::select(model, collection, pathway, size, NES, pval, padj) |>
  dplyr::arrange(model, collection, padj)

vias_inflamatorias <- gsea_resultados |>
  dplyr::filter(collection %in% c("Hallmark", "GO_BP", "Reactome", "ImmuneSigDB"), stringr::str_detect(pathway, patron_inflamatorio)) |>
  dplyr::select(model, collection, pathway, size, NES, pval, padj) |>
  dplyr::arrange(model, collection, padj)

guardar_tabla(vias_epiteliales, "15_epithelial_related_gene_sets_n29.csv")
guardar_tabla(vias_inflamatorias, "16_inflammatory_related_gene_sets_n29.csv")

# seleccionar los principales procesos epiteliales del modelo principal
datos_epiteliales <- vias_epiteliales |>
  dplyr::filter(model == "Primary model", !is.na(padj), padj < 0.05) |>
  dplyr::mutate(direction = if_else(NES > 0, "Asthma", "Control")) |>
  dplyr::group_by(collection, direction) |>
  dplyr::slice_min(padj, n = 5, with_ties = FALSE) |>
  dplyr::ungroup()

if (nrow(datos_epiteliales) > 0) {
  p_epitelio <- crear_dotplot(datos_epiteliales, "Epithelial-related pathway enrichment in asthma", "Exploratory keyword-based selection | Primary model | FDR < 0.05") +
    facet_grid(collection ~ ., scales = "free_y", space = "free_y")
  
  print(p_epitelio)
  guardar_figura(p_epitelio, "06_epithelial_pathway_enrichment_n29", 13, max(6, 0.45 * nrow(datos_epiteliales) + 2))
}

# reducir la redundancia de los procesos go del modelo principal
go_significativos <- gsea_resultados |>
  dplyr::filter(model == "Primary model", collection == "GO_BP", !is.na(padj), padj < 0.05) |>
  dplyr::arrange(pval)

if (nrow(go_significativos) > 0) {
  # limitar el analisis de redundancia a los 100 procesos principales
  go_revision <- go_significativos |> dplyr::slice_head(n = 100)
  
  set.seed(123)
  
  go_colapsados <- fgsea::collapsePathways(fgseaRes = data.table::as.data.table(go_revision), pathways = colecciones$GO_BP, stats = rankings[["Primary model"]], pval.threshold = 0.05, nperm = 1000)
  
  go_redundancia <- go_revision |>
    dplyr::mutate(main_pathway = pathway %in% go_colapsados$mainPathways, parent_pathway = unname(go_colapsados$parentPathways[pathway])) |>
    dplyr::select(pathway, size, NES, padj, main_pathway, parent_pathway) |>
    dplyr::arrange(dplyr::desc(main_pathway), padj)
  
  guardar_tabla(go_redundancia, "17_go_bp_redundancy_summary_n29.csv")
}

# extraer y anotar los genes leading-edge de los cinco grupos
leading_edge <- gsea_resultados |>
  dplyr::filter(!is.na(padj), padj < 0.05) |>
  dplyr::select(model, collection, pathway, NES, pathway_fdr = padj, leadingEdge) |>
  tidyr::unnest_longer(leadingEdge, values_to = "ensembl_id") |>
  dplyr::filter(!is.na(ensembl_id)) |>
  dplyr::left_join(anotacion_ranking |> dplyr::select(gene_id, ensembl_id, gene_symbol, gene_name, entrez_id), by = "ensembl_id", relationship = "many-to-one") |>
  dplyr::left_join(tabla_rankings |> dplyr::select(model, ensembl_id, wald_stat), by = c("model", "ensembl_id"), relationship = "many-to-one")

# integrar la expresion diferencial de los genes leading-edge
tabla_de_long <- purrr::imap_dfr(resultados_modelos, function(datos, nombre) {
  datos |>
    dplyr::select(gene_id, log2FoldChange, gene_fdr = padj) |>
    dplyr::mutate(model = nombre)
})

leading_edge <- leading_edge |>
  dplyr::left_join(tabla_de_long, by = c("model", "gene_id"), relationship = "many-to-one")

guardar_tabla(leading_edge, "18_gsea_leading_edge_genes_n29.csv")

# identificar genes recurrentes dentro de cada coleccion
resumen_leading <- leading_edge |>
  dplyr::group_by(model, collection, ensembl_id, gene_symbol, gene_name) |>
  dplyr::summarise(n_gene_sets = dplyr::n_distinct(pathway), n_asthma_enriched = dplyr::n_distinct(pathway[NES > 0]), n_control_enriched = dplyr::n_distinct(pathway[NES < 0]), log2FoldChange = dplyr::first(log2FoldChange), gene_fdr = dplyr::first(gene_fdr), .groups = "drop") |>
  dplyr::arrange(model, collection, dplyr::desc(n_gene_sets))

guardar_tabla(resumen_leading, "19_leading_edge_gene_frequency_n29.csv")

# identificar las vias relacionadas con los genes persistentes
leading_persistentes <- leading_edge |>
  dplyr::filter(gene_id %in% genes_persistentes$gene_id) |>
  dplyr::arrange(gene_symbol, model, pathway_fdr)

guardar_tabla(leading_persistentes, "20_persistent_genes_leading_edge_n29.csv")

# visualizar curvas de enriquecimiento de vias biologicas relevantes
vias_revision <- c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_APICAL_JUNCTION", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "GOBP_KERATINIZATION", "GOBP_INTRACILIARY_TRANSPORT", "REACTOME_CILIUM_ASSEMBLY", "REACTOME_KERATINIZATION")

resumen_vias_revision <- comparacion_vias |>
  dplyr::filter(pathway %in% vias_revision)

guardar_tabla(resumen_vias_revision, "21_selected_pathway_model_comparison_n29.csv")

# generar curvas para hasta seis vias significativas del modelo principal
curvas_seleccionadas <- gsea_resultados |>
  dplyr::filter(model == "Primary model", pathway %in% vias_revision, !is.na(padj), padj < 0.05) |>
  dplyr::slice_min(padj, n = 6, with_ties = FALSE)

for (i in seq_len(nrow(curvas_seleccionadas))) {
  via <- curvas_seleccionadas$pathway[i]
  coleccion <- as.character(curvas_seleccionadas$collection[i])
  
  p_curva <- fgsea::plotEnrichment(colecciones[[coleccion]][[via]], rankings[["Primary model"]]) +
    labs(title = limpiar_nombre(via), subtitle = sprintf("%s | Primary model | NES = %.2f | FDR = %.2e", coleccion, curvas_seleccionadas$NES[i], curvas_seleccionadas$padj[i]), x = "Genes ranked by DESeq2 Wald statistic (Asthma to Control)", y = "Running enrichment score") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))
  
  print(p_curva)
  guardar_figura(p_curva, paste0("07_enrichment_", tolower(via), "_n29"), 10, 5.5)
}
# nota: la frecuencia leading-edge depende del solapamiento entre conjuntos
# nota: no interpretar la frecuencia como una prueba independiente de importancia biologica

# 7. explorar las firmas asociadas con tipos celulares
# a. identificar firmas c8 relacionadas con pulmon y vias respiratorias
patron_pulmon <- "LUNG|AIRWAY|BRONCH|TRACHEA|PULMONARY|RESPIRATORY"

firmas_c8_pulmon <- gsea_resultados |>
  dplyr::filter(collection == "Cell_type") |>
  dplyr::select(model, collection, pathway, size, NES, pval, padj, direction) |>
  dplyr::left_join(anotacion_vias, by = c("collection", "pathway"), relationship = "many-to-one") |>
  dplyr::filter(stringr::str_detect(paste(pathway, gs_description), stringr::regex(patron_pulmon, ignore_case = TRUE))) |>
  dplyr::arrange(model, padj)

guardar_tabla(firmas_c8_pulmon, "22_c8_lung_airway_signatures_n29.csv")
print(firmas_c8_pulmon |> dplyr::filter(model == "Primary model") |> dplyr::select(pathway, NES, padj) |> dplyr::slice_head(n = 20), n = Inf, width = Inf)

datos_c8 <- firmas_c8_pulmon |>
  dplyr::filter(model == "Primary model", !is.na(padj), padj < 0.05) |>
  dplyr::group_by(direction) |>
  dplyr::slice_min(padj, n = 8, with_ties = FALSE) |>
  dplyr::ungroup()

if (nrow(datos_c8) > 0) {
  p_c8 <- crear_dotplot(datos_c8, "Lung and airway cell-type-associated signatures", "MSigDB C8 | Exploratory selection | Primary model | FDR < 0.05")
  
  print(p_c8)
  guardar_figura(p_c8, "08_c8_lung_airway_signatures_n29", 13, max(5, 0.5 * nrow(datos_c8) + 2))
}

# nota: la seleccion pulmonar se realiza despues del gsea global de c8
# nota: no recalcular fdr tras seleccionar las firmas pulmonares

# b. preparar la expresion transformada para las firmas celulares
matriz_vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))

matriz_z <- t(scale(t(matriz_vst)))
matriz_z <- matriz_z[apply(matriz_z, 1, function(x) all(is.finite(x))), , drop = FALSE]

# seleccionar una entrada representativa por simbolo
representantes <- anotacion_rnaseq |>
  dplyr::filter(!is.na(gene_symbol), gene_symbol != "", gene_id %in% rownames(matriz_z)) |>
  dplyr::filter(gene_symbol != "TJP1" | ensembl_id == "ENSG00000104067") |>
  dplyr::filter(gene_symbol != "PTPRC" | ensembl_id == "ENSG00000081237") |>
  dplyr::mutate(mean_vst = rowMeans(matriz_vst)[gene_id]) |>
  dplyr::arrange(dplyr::desc(mean_vst), gene_id) |>
  dplyr::distinct(gene_symbol, .keep_all = TRUE)

# c. definir firmas exploratorias mediante marcadores biologicos
# basal: regeneracion y mantenimiento del epitelio
# ciliated: transporte mucociliar
# goblet: diferenciacion secretora y produccion de mucinas
# club: funciones secretoras y protectoras
# suprabasal: diferenciacion escamosa y remodelacion epitelial
# immune: expresion asociada con leucocitos
# eosinophil: expresion asociada con eosinofilos

marcadores <- list(
  Basal = c("KRT5", "TP63", "KRT15"),
  Ciliated = c("FOXJ1", "DNAH5", "TPPP3"),
  Goblet = c("MUC5AC", "SPDEF", "AGR2"),
  Club = c("SCGB1A1", "SCGB3A1", "CYP2F1"),
  Suprabasal = c("KRT4", "KRT13", "KRT16"),
  Immune = c("PTPRC", "CORO1A", "LCP1"),
  Eosinophil = c("EPX", "PRG2", "CLC")
)

# referencias de los marcadores epiteliales
# https://pmc.ncbi.nlm.nih.gov/articles/PMC7389881/
# https://pmc.ncbi.nlm.nih.gov/articles/PMC8159066/
# https://pmc.ncbi.nlm.nih.gov/articles/PMC11283004/
# https://pmc.ncbi.nlm.nih.gov/articles/PMC11031335/

# nota: los paneles son exploratorios y los marcadores no son exclusivos
# nota: no incluir clca1, cst1 ni ceacam21 en las firmas

# verificar la cobertura de los marcadores
tabla_marcadores <- tibble(signature = rep(names(marcadores), lengths(marcadores)), gene_symbol = unlist(marcadores, use.names = FALSE)) |>
  dplyr::left_join(representantes |> dplyr::select(gene_symbol, gene_id, ensembl_id), by = "gene_symbol", relationship = "many-to-one") |>
  dplyr::mutate(available = !is.na(gene_id))

resumen_marcadores <- tabla_marcadores |>
  dplyr::group_by(signature) |>
  dplyr::summarise(expected_markers = dplyr::n(), available_markers = sum(available), coverage_pct = 100 * mean(available), usable_signature = available_markers >= 2, .groups = "drop")

print(tabla_marcadores, n = Inf, width = Inf)
print(resumen_marcadores, n = Inf, width = Inf)
guardar_tabla(tabla_marcadores, "23_cell_signature_marker_coverage_n29.csv")
guardar_tabla(resumen_marcadores, "24_cell_signature_coverage_summary_n29.csv")

# calcular los puntajes medios de expresion estandarizada
firmas_validas <- resumen_marcadores |>
  dplyr::filter(usable_signature) |>
  dplyr::pull(signature)

stopifnot(length(firmas_validas) > 0)

scores_celulares <- purrr::map_dfr(firmas_validas, function(firma) {
  ids <- tabla_marcadores |>
    dplyr::filter(signature == firma, available) |>
    dplyr::pull(gene_id)
  
  tibble(srr = colnames(matriz_z), signature = firma, score = colMeans(matriz_z[ids, , drop = FALSE]), n_markers = length(ids))
}) |>
  dplyr::left_join(manifest |> dplyr::select(srr, rnaseq_group, recruitment_source, age, sex, bal_eos_pct), by = "srr", relationship = "many-to-one")

stopifnot(all(is.finite(scores_celulares$score)), !anyNA(scores_celulares$rnaseq_group))
guardar_tabla(scores_celulares, "25_cell_signature_scores_n29.csv")

# d. evaluar las firmas celulares en los tres modelos
formulas_celulares <- list(
  "Primary model" = score ~ recruitment_source + rnaseq_group,
  "BAL-adjusted model" = score ~ recruitment_source + bal_eos_pct + rnaseq_group,
  "Age/sex-adjusted model" = score ~ recruitment_source + age + sex + rnaseq_group
)

modelos_celulares <- purrr::imap_dfr(formulas_celulares, function(formula, nombre) {
  scores_celulares |>
    dplyr::group_by(signature) |>
    dplyr::group_modify(~{
      modelo <- stats::lm(formula, data = .x)
      
      broom::tidy(modelo, conf.int = TRUE) |>
        dplyr::filter(term == "rnaseq_groupAsthma") |>
        dplyr::transmute(n_samples = stats::nobs(modelo), estimate = estimate, std_error = std.error, ci_low = conf.low, ci_high = conf.high, pvalue = p.value)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(model = nombre, padj = p.adjust(pvalue, method = "BH"))
}) |>
  dplyr::mutate(model = factor(model, levels = names(formulas_celulares))) |>
  dplyr::arrange(model, padj)

print(modelos_celulares, n = Inf, width = Inf)
guardar_tabla(modelos_celulares, "26_cell_signature_model_associations_n29.csv")

# visualizar las firmas por participante
p_celulares <- ggplot(scores_celulares, aes(rnaseq_group, score, color = rnaseq_group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.15) +
  geom_point(aes(shape = recruitment_source), position = position_jitter(width = 0.12, height = 0, seed = 42), size = 2.5, alpha = 0.85) +
  facet_wrap(~signature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = colores) +
  labs(title = "Cell-type-associated expression signatures in asthma", subtitle = "Exploratory marker-based scores | n = 29", x = NULL, y = "Mean standardized gene expression (VST z-score)", color = "Clinical group", shape = "Recruitment cohort", caption = "Scores describe relative marker expression and do not represent estimated cellular proportions.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

print(p_celulares)
guardar_figura(p_celulares, "09_cell_type_expression_signatures_n29", 14, 8)

# visualizar las asociaciones de las firmas en los tres modelos
datos_forest_celular <- modelos_celulares |>
  dplyr::mutate(evidence = if_else(!is.na(padj) & padj < 0.05, "FDR < 0.05", "Not significant"))

posicion <- position_dodge(width = 0.65)

p_forest_celular <- ggplot(datos_forest_celular, aes(estimate, signature, color = model, group = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15, position = posicion) +
  geom_point(aes(shape = evidence), size = 3, position = posicion) +
  scale_color_manual(values = colores_modelos) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "Not significant" = 1)) +
  labs(title = "Cell-associated expression differences across statistical models", subtitle = "Adjusted linear regression | Asthma vs Control | n = 29", x = "Estimated difference in marker expression score", y = NULL, color = "Statistical model", shape = "Panel significance", caption = "Lines indicate unadjusted 95% confidence intervals. BH correction is applied across the tested signatures within each model.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.box = "vertical", plot.title = element_text(face = "bold"))

print(p_forest_celular)
guardar_figura(p_forest_celular, "10_cell_signature_model_comparison_n29", 12, 7)

# nota: las firmas pueden reflejar abundancia celular, actividad transcripcional o ambas

# 8. relacionar las firmas celulares con los procesos biologicos
# seleccionar procesos relevantes para la funcion epitelial y la inflamacion
vias_correlacion <- list(
  Cilium_assembly = colecciones$Reactome[["REACTOME_CILIUM_ASSEMBLY"]],
  Keratinization = colecciones$GO_BP[["GOBP_KERATINIZATION"]],
  Regulation_of_secretion = colecciones$GO_BP[["GOBP_REGULATION_OF_SECRETION"]],
  Apical_junction = colecciones$Hallmark[["HALLMARK_APICAL_JUNCTION"]],
  Interferon_gamma = colecciones$Hallmark[["HALLMARK_INTERFERON_GAMMA_RESPONSE"]],
  TNFA_NFKB = colecciones$Hallmark[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]]
)

# preparar la matriz de expresion con identificadores ensembl unicos
anotacion_z <- anotacion_rnaseq |>
  dplyr::filter(gene_id %in% rownames(matriz_z))

matriz_z_ensembl <- matriz_z[anotacion_z$gene_id, , drop = FALSE]
rownames(matriz_z_ensembl) <- anotacion_z$ensembl_id

# excluir los marcadores de las firmas celulares para evitar solapamiento directo
ids_marcadores <- tabla_marcadores |>
  dplyr::filter(available) |>
  dplyr::pull(ensembl_id) |>
  unique()

genes_vias_scores <- lapply(vias_correlacion, function(ids) setdiff(intersect(ids, rownames(matriz_z_ensembl)), ids_marcadores))
cobertura_scores_vias <- tibble(pathway = names(vias_correlacion), original_gene_set_size = lengths(vias_correlacion), available_genes = lengths(genes_vias_scores), usable_pathway = available_genes >= 10)
print(cobertura_scores_vias, n = Inf)
guardar_tabla(cobertura_scores_vias, "27_pathway_score_coverage_n29.csv")
genes_vias_validos <- genes_vias_scores[lengths(genes_vias_scores) >= 10]

if (length(genes_vias_validos) > 0) {
  
  # calcular los puntajes de expresion de las vias
  scores_pathways <- purrr::imap_dfr(genes_vias_validos, function(ids, nombre) {
    tibble(srr = colnames(matriz_z_ensembl), pathway = nombre, pathway_score = colMeans(matriz_z_ensembl[ids, , drop = FALSE]), n_genes = length(ids))
  })
  
  guardar_tabla(scores_pathways, "28_pathway_expression_scores_n29.csv")
  
  # combinar las firmas celulares y las vias por participante
  datos_correlacion <- scores_celulares |>
    dplyr::inner_join(scores_pathways, by = "srr", relationship = "many-to-many")
  
  # evaluar asociaciones lineales ajustadas por grupo clinico y cohorte
  asociaciones_vias <- datos_correlacion |>
    dplyr::group_by(signature, pathway) |>
    dplyr::group_modify(~{
      if (sd(.x$score) == 0 || sd(.x$pathway_score) == 0) return(tibble(n_samples = nrow(.x), estimate = NA_real_, std_error = NA_real_, pvalue = NA_real_))
      
      modelo <- stats::lm(scale(pathway_score) ~ recruitment_source + rnaseq_group + scale(score), data = .x)
      
      broom::tidy(modelo) |>
        dplyr::filter(term == "scale(score)") |>
        dplyr::transmute(n_samples = stats::nobs(modelo), estimate = estimate, std_error = std.error, pvalue = p.value)
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))
  
  print(asociaciones_vias, n = Inf, width = Inf)
  guardar_tabla(asociaciones_vias, "29_cell_signature_pathway_associations_n29.csv")
  
  # visualizar las asociaciones ajustadas
  limite_asociaciones <- max(abs(asociaciones_vias$estimate), na.rm = TRUE)
  
  if (is.finite(limite_asociaciones) && limite_asociaciones > 0) {
    p_asociaciones <- ggplot(asociaciones_vias, aes(signature, pathway, fill = estimate)) +
      geom_tile(color = "white", linewidth = 0.7) +
      geom_text(aes(label = if_else(is.na(estimate), "NA", sprintf("%.2f%s", estimate, if_else(!is.na(padj) & padj < 0.05, "*", "")))), size = 3.8) +
      scale_fill_gradient2(low = "#315C96", mid = "white", high = "#C76C59", midpoint = 0, limits = c(-limite_asociaciones, limite_asociaciones)) +
      labs(title = "Cell-associated signatures and biological pathway scores", subtitle = "Exploratory standardized regression adjusted for clinical group and recruitment cohort", x = "Cell-associated expression signature", y = "Biological pathway", fill = "Standardized coefficient", caption = "Shared marker genes were excluded from pathway scores. Asterisks indicate BH-adjusted FDR < 0.05 across all tested associations.") +
      theme_minimal(base_size = 12) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right", plot.title = element_text(face = "bold"))
    
    print(p_asociaciones)
    guardar_figura(p_asociaciones, "11_cell_signature_pathway_associations_n29", 13, 7)
  }
}
# nota: los puntajes medios no son medidas directas de actividad molecular
# nota: las asociaciones no demuestran composicion celular ni causalidad

# 9. evaluar los genes persistentes y las firmas celulares
# evaluar si las diferencias de expresion persisten al ajustar por firmas celulares
# utilizar modelos lineales sobre expresion vst como analisis exploratorio
# ajustar por una sola firma a la vez debido al tamano de la muestra
# no interpretar estos modelos como deconvolucion celular

stopifnot(all(genes_persistentes$gene_id %in% rownames(matriz_vst)))

datos_persistentes <- matriz_vst[genes_persistentes$gene_id, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column("gene_id") |>
  tidyr::pivot_longer(-gene_id, names_to = "srr", values_to = "expression_vst") |>
  dplyr::left_join(genes_persistentes |> dplyr::select(gene_id, gene_symbol), by = "gene_id", relationship = "many-to-one") |>
  dplyr::left_join(manifest |> dplyr::select(srr, rnaseq_group, recruitment_source, age, sex, bal_eos_pct), by = "srr", relationship = "many-to-one")

# verificar que los genes evaluados no formen parte de las firmas
stopifnot(!any(genes_persistentes$gene_id %in% tabla_marcadores$gene_id, na.rm = TRUE))

datos_sensibilidad <- datos_persistentes |>
  dplyr::inner_join(scores_celulares |> dplyr::select(srr, signature, score), by = "srr", relationship = "many-to-many")

# comparar el modelo principal con modelos ajustados por cada firma
sensibilidad_celular <- datos_sensibilidad |>
  dplyr::group_by(gene_symbol, signature) |>
  dplyr::group_modify(~{
    modelo_base <- stats::lm(expression_vst ~ recruitment_source + rnaseq_group, data = .x)
    modelo_ajustado <- stats::lm(expression_vst ~ recruitment_source + score + rnaseq_group, data = .x)
    
    efecto_base <- broom::tidy(modelo_base, conf.int = TRUE) |>
      dplyr::filter(term == "rnaseq_groupAsthma")
    
    efecto_ajustado <- broom::tidy(modelo_ajustado, conf.int = TRUE) |>
      dplyr::filter(term == "rnaseq_groupAsthma")
    
    diseno <- model.matrix(modelo_ajustado)
    modelo_firma <- stats::lm(score ~ recruitment_source + rnaseq_group, data = .x)
    
    tibble(n_samples = stats::nobs(modelo_ajustado), estimate_primary = efecto_base$estimate, se_primary = efecto_base$std.error, pvalue_primary = efecto_base$p.value, estimate_adjusted = efecto_ajustado$estimate, se_adjusted = efecto_ajustado$std.error, ci_low_adjusted = efecto_ajustado$conf.low, ci_high_adjusted = efecto_ajustado$conf.high, pvalue_adjusted = efecto_ajustado$p.value, full_rank = qr(diseno)$rank == ncol(diseno), signature_covariate_r2 = summary(modelo_firma)$r.squared)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    padj_adjusted = p.adjust(pvalue_adjusted, method = "BH"),
    same_direction = sign(estimate_primary) == sign(estimate_adjusted),
    attenuation_pct = if_else(abs(estimate_primary) > 0 & same_direction, 100 * (1 - abs(estimate_adjusted) / abs(estimate_primary)), NA_real_),
    delta_se = se_adjusted - se_primary
  ) |>
  dplyr::arrange(gene_symbol, padj_adjusted)

print(sensibilidad_celular, n = Inf, width = Inf)

guardar_tabla(sensibilidad_celular, "30_persistent_genes_cell_signature_sensitivity_n29.csv")

# visualizar los cambios de efecto tras ajustar por las firmas
datos_sensibilidad_plot <- sensibilidad_celular |>
  dplyr::filter(full_rank, is.finite(estimate_adjusted)) |>
  dplyr::mutate(signature = factor(signature, levels = rev(firmas_validas)), evidence = if_else(!is.na(padj_adjusted) & padj_adjusted < 0.05, "FDR < 0.05", "Not significant"))

if (nrow(datos_sensibilidad_plot) > 0) {
  p_sensibilidad <- ggplot(datos_sensibilidad_plot, aes(estimate_adjusted, signature, color = evidence)) +
    geom_vline(xintercept = 0, color = "grey65") +
    geom_vline(aes(xintercept = estimate_primary), linetype = "dashed", color = "#315C96") +
    geom_errorbar(aes(xmin = ci_low_adjusted, xmax = ci_high_adjusted), orientation = "y", width = 0.15, linewidth = 0.7) +
    geom_point(size = 3) +
    facet_wrap(~gene_symbol, scales = "free_x", nrow = 1) +
    scale_color_manual(values = c("FDR < 0.05" = "#315C96", "Not significant" = "grey60")) +
    labs(title = "Persistent gene expression after cell-signature adjustment", subtitle = "Exploratory VST-based regression | One cell signature per model | n = 29", x = "Adjusted asthma-associated expression difference (VST units)", y = "Cell-associated expression signature", color = "Statistical evidence", caption = "Dashed lines indicate primary VST-model estimates. Intervals show unadjusted 95% confidence intervals. Signature adjustment does not establish cell-intrinsic expression.") +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", strip.text = element_text(face = "italic", size = 13), plot.title = element_text(face = "bold"))
  
  print(p_sensibilidad)
  guardar_figura(p_sensibilidad, "12_persistent_gene_cell_signature_sensitivity_n29", 14, 7)
}

# explorar las asociaciones entre las firmas celulares y los eosinofilos en bal
asociaciones_celulares_bal <- scores_celulares |>
  dplyr::group_by(signature) |>
  dplyr::group_modify(~{
    modelo <- stats::lm(score ~ recruitment_source + rnaseq_group + bal_eos_pct, data = .x)
    
    broom::tidy(modelo, conf.int = TRUE) |>
      dplyr::filter(term == "bal_eos_pct") |>
      dplyr::transmute(n_samples = stats::nobs(modelo), estimate = estimate, std_error = std.error, ci_low = conf.low, ci_high = conf.high, pvalue = p.value)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))

print(asociaciones_celulares_bal, n = Inf, width = Inf)

guardar_tabla(asociaciones_celulares_bal, "31_cell_signature_bal_associations_n29.csv")

# visualizar los puntajes celulares frente a los eosinofilos en bal
p_celulares_bal <- ggplot(scores_celulares, aes(bal_eos_pct, score, color = rnaseq_group, shape = recruitment_source)) +
  geom_point(size = 2.5, alpha = 0.85) +
  facet_wrap(~signature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = colores) +
  labs(title = "Cell-associated expression signatures and BAL eosinophils", subtitle = "Exploratory participant-level analysis | n = 29", x = "BAL eosinophils (%)", y = "Mean standardized marker expression", color = "Clinical group", shape = "Recruitment cohort", caption = "BAL eosinophils describe airway inflammation, whereas marker scores describe relative transcriptomic signatures.") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

print(p_celulares_bal)
guardar_figura(p_celulares_bal, "13_cell_signatures_bal_eosinophils_n29", 14, 8)

# nota: este analisis utiliza genes seleccionados previamente en la misma cohorte
# nota: la persistencia de una asociacion no demuestra independencia de la composicion celular

# 10. exportar los resumenes y documentar la reproducibilidad
# preparar la tabla de las colecciones seleccionadas
tabla_colecciones <- resumen_colecciones |>
  dplyr::left_join(resumen_cobertura |> dplyr::select(collection, eligible_gene_sets), by = "collection") |>
  dplyr::transmute(Collection = collection_code, Subcollection = subcollection, Analysis = analysis_level, `Available gene sets` = available_gene_sets, `Eligible gene sets` = eligible_gene_sets, `MSigDB version` = db_version)

guardar_tabla_jpg(tabla_colecciones, "14_msigdb_collections", "Selected human MSigDB gene set collections", 14, 3)

# preparar la tabla resumen de los rankings
tabla_ranking_presentacion <- resumen_rankings |>
  dplyr::transmute(Model = model, Samples = n_samples, `Prefiltered genes` = prefiltered_genes, `Ranked genes` = ranked_genes, `Positive statistics` = positive_statistics, `Negative statistics` = negative_statistics)

guardar_tabla_jpg(tabla_ranking_presentacion, "15_gsea_ranking_summary_n29", "RNA-seq gene rankings for functional enrichment", 14, 2.5)

# preparar la tabla resumen del enriquecimiento
tabla_gsea_presentacion <- resumen_gsea |>
  dplyr::transmute(Model = model, Collection = collection, Tested = tested_gene_sets, `Valid FDR` = valid_fdr, Significant = significant_fdr05, `Enriched in asthma` = enriched_asthma, `Enriched in control` = enriched_control)

guardar_tabla_jpg(tabla_gsea_presentacion, "16_gsea_model_summary_n29", "Functional enrichment across statistical models", 14, 7)

# preparar la tabla de robustez de las vias
tabla_robustez_presentacion <- resumen_robustez |>
  dplyr::transmute(Collection = collection, Primary = primary_significant, `BAL-adjusted` = bal_significant, `Age/sex-adjusted` = age_sex_significant, `Persistent after BAL` = persistent_after_bal, `Persistent after age/sex` = persistent_after_age_sex, `All models` = persistent_all_models)

guardar_tabla_jpg(tabla_robustez_presentacion, "17_gsea_robustness_summary_n29", "Persistence of significant gene set enrichment", 15, 3)

# preparar la tabla de cobertura de las firmas celulares
tabla_cobertura_celular <- resumen_marcadores |>
  dplyr::transmute(Signature = signature, `Expected markers` = expected_markers, `Available markers` = available_markers, `Coverage (%)` = round(coverage_pct, 1), `Usable signature` = if_else(usable_signature, "Yes", "No"))

guardar_tabla_jpg(tabla_cobertura_celular, "18_cell_signature_coverage_n29", "Coverage of cell-associated expression markers", 11, 3.5)

# preparar la tabla de asociaciones celulares
tabla_celular_presentacion <- modelos_celulares |>
  dplyr::transmute(Model = model, Signature = signature, Samples = n_samples, Estimate = round(estimate, 3), SE = round(std_error, 3), `P-value` = formatC(pvalue, format = "e", digits = 2), FDR = formatC(padj, format = "e", digits = 2))

guardar_tabla_jpg(tabla_celular_presentacion, "19_cell_signature_model_summary_n29", "Cell-associated expression differences across models", 13, max(4, 0.4 * nrow(tabla_celular_presentacion) + 1))

# preparar la tabla de sensibilidad de los genes persistentes
tabla_sensibilidad_presentacion <- sensibilidad_celular |>
  dplyr::transmute(Gene = gene_symbol, Signature = signature, `Primary effect` = round(estimate_primary, 3), `Adjusted effect` = round(estimate_adjusted, 3), `Attenuation (%)` = round(attenuation_pct, 1), FDR = formatC(padj_adjusted, format = "e", digits = 2))

guardar_tabla_jpg(tabla_sensibilidad_presentacion, "20_persistent_genes_cell_signature_summary_n29", "Exploratory cell-signature adjustment of persistent genes", 14, max(4, 0.4 * nrow(tabla_sensibilidad_presentacion) + 1))

# documentar los parametros del analisis
parametros_gsea <- tibble::tribble(
  ~parameter, ~value,
  "Dataset", "Final bronchial epithelial RNA-seq cohort",
  "Participants", "29 (14 asthma, 15 control)",
  "Database", "Human Molecular Signatures Database (MSigDB)",
  "Database version", paste(unique(msigdb_seleccion$db_version), collapse = ", "),
  "Species", "Homo sapiens",
  "Primary collections", "H; C5:GO:BP; C2:CP:REACTOME",
  "Exploratory collections", "C7:IMMUNESIGDB; C8",
  "Gene identifiers", "Ensembl gene IDs",
  "Ranking statistic", "Signed DESeq2 Wald statistic",
  "Gene universe", "Common valid Wald tests across all three models",
  "GSEA method", "fgseaMultilevel",
  "Minimum gene set size", as.character(min_genes),
  "Maximum gene set size", as.character(max_genes),
  "Epsilon", "0",
  "Random seed", "123",
  "Multiple-testing correction", "BH within each collection and model",
  "Significance threshold", "FDR < 0.05",
  "Primary model", "recruitment_source + rnaseq_group",
  "BAL-adjusted model", "recruitment_source + bal_eos_pct + rnaseq_group",
  "Age/sex-adjusted model", "recruitment_source + age + sex + rnaseq_group",
  "Cell signature method", "Mean gene-wise standardized VST expression",
  "Minimum markers per cell signature", "2",
  "Cell signature adjustment", "Exploratory VST regression, one signature at a time",
  "Cellular interpretation", "Relative marker expression, not cellular proportions"
)

guardar_tabla(parametros_gsea, "32_gsea_analysis_parameters_n29.csv")

# documentar las versiones de los paquetes utilizados
paquetes <- c("tidyverse", "DESeq2", "SummarizedExperiment", "msigdbr", "fgsea", "data.table", "ggplot2", "gridExtra", "broom")
versiones <- tibble(package = paquetes, version = vapply(paquetes, function(p) as.character(packageVersion(p)), character(1)))
print(versiones, n = Inf)
guardar_tabla(versiones, "33_gsea_package_versions_n29.csv")
writeLines(R.version.string, file.path(tabdir, "gsea_R_version_n29.txt"))

# comparar las firmas epiteliales del pulmon adulto entre los tres modelos
# utilizar las firmas de travaglini y mantener el fdr original de c8
firmas_adultas <- firmas_c8_pulmon |>
  dplyr::filter(stringr::str_detect(pathway, "^TRAVAGLINI_LUNG_"), stringr::str_detect(pathway, "BASAL|GOBLET|CLUB|CILIAT|SECRETORY|IONOCYTE|TUFT|NEUROENDOCRINE"))

firmas_seleccionadas <- firmas_adultas |>
  dplyr::group_by(pathway) |>
  dplyr::filter(any(!is.na(padj) & padj < 0.05)) |>
  dplyr::ungroup()

guardar_tabla(firmas_adultas, "34_c8_adult_lung_epithelial_signatures_n29.csv")

datos_c8_adultos <- firmas_seleccionadas |>
  dplyr::mutate(pathway_label = stringr::str_remove(pathway, "^TRAVAGLINI_LUNG_"), pathway_label = limpiar_nombre(pathway_label), label = sprintf("%.2f%s", NES, if_else(!is.na(padj) & padj < 0.05, "*", "")))

limite_c8 <- max(abs(datos_c8_adultos$NES), na.rm = TRUE)

p_c8_adultos <- ggplot(datos_c8_adultos, aes(model, pathway_label, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = label), size = 4) +
  scale_fill_gradient2(low = colores["Control"], mid = "white", high = colores["Asthma"], midpoint = 0, limits = c(-limite_c8, limite_c8)) +
  labs(title = "Adult lung epithelial cell-associated signatures",
       subtitle = "MSigDB C8 | Travaglini human lung atlas | n = 29",
       x = NULL, y = NULL, fill = "NES",
       caption = "Asterisks indicate FDR < 0.05 within the full C8 collection. Enrichment does not represent cellular proportions.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"), legend.position = "right")

print(p_c8_adultos)
guardar_figura(p_c8_adultos, "21_c8_adult_lung_epithelial_signatures_n29", 11, max(4.5, 0.5 * dplyr::n_distinct(datos_c8_adultos$pathway) + 2))
