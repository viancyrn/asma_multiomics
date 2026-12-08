# 1. preparar el entorno y la cohorte final
library(tidyverse)
library(GEOquery)
library(minfi)
library(matrixStats)
library(ggrepel)
library(gridExtra)
# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

outdir <- "results/dna_methylation/qc"
tabdir <- file.path(outdir, "tables")
figdir <- file.path(outdir, "figures")
rawdir <- "data/dna_methylation/idat"
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)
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
n_probes_pca <- 2000
n_probes_density <- 3000
# utilizar la misma cohorte que en los analisis transcriptomicos
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE) |>
  dplyr::mutate(rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex), age = as.numeric(age), bal_eos_pct = as.numeric(bal_eos_pct), batch = factor(batch))
variables_requeridas <- c("srr", "methylation_gsm", "rnaseq_group", "recruitment_source", "age", "sex", "bal_eos_pct", "batch")
stopifnot(all(variables_requeridas %in% names(manifest)), nrow(manifest) == 29, !anyDuplicated(manifest$srr), !anyDuplicated(manifest$methylation_gsm), !anyNA(manifest[, variables_requeridas]), all(is.finite(manifest$age)), all(is.finite(manifest$bal_eos_pct)))
table(manifest$rnaseq_group)
table(manifest$recruitment_source, manifest$rnaseq_group)
table(manifest$batch, manifest$rnaseq_group)
table(manifest$batch, manifest$recruitment_source)
# comprobar las exclusiones del qc transcriptomico
manifest_n31 <- readr::read_csv("data/metadata/multiomics_sample_manifest_n31_with_srr.csv", show_col_types = FALSE)
stopifnot(nrow(manifest_n31) == 31, all(manifest$srr %in% manifest_n31$srr))
muestras_excluidas <- manifest_n31 |>
  dplyr::filter(!srr %in% manifest$srr) |>
  dplyr::select(geo_id, srr, methylation_gsm, rnaseq_group) |>
  dplyr::mutate(reason = "Excluded to preserve the final paired RNA-seq cohort")
stopifnot(setequal(muestras_excluidas$srr, c("SRR19020907", "SRR19020966")))
mapeo_n31 <- manifest_n31$methylation_gsm[match(manifest$srr, manifest_n31$srr)]
stopifnot(identical(as.character(mapeo_n31), as.character(manifest$methylation_gsm)))
print(muestras_excluidas)
guardar_tabla(manifest, "01_methylation_sample_manifest_n29.csv")
guardar_tabla(muestras_excluidas, "02_paired_cohort_exclusions.csv")
# 2. cargar las matrices de metilacion procesadas
# conservar la matriz original de 31 muestras como entrada
matriz_m_n31 <- readRDS("results/dna_methylation/methylation_mvalues_n31.rds")
stopifnot(is.matrix(matriz_m_n31), is.numeric(matriz_m_n31), !is.null(rownames(matriz_m_n31)), !anyDuplicated(rownames(matriz_m_n31)), !anyDuplicated(colnames(matriz_m_n31)), all(manifest$methylation_gsm %in% colnames(matriz_m_n31)))
dim(matriz_m_n31)
# seleccionar las 29 muestras antes del filtrado adicional
matriz_m_inicial <- matriz_m_n31[, manifest$methylation_gsm, drop = FALSE]
stopifnot(ncol(matriz_m_inicial) == 29, identical(colnames(matriz_m_inicial), manifest$methylation_gsm))
# convertir los m-values a beta-values derivados
matriz_beta_inicial <- plogis(matriz_m_inicial * log(2))
dim(matriz_m_inicial)
range(matriz_m_inicial, finite = TRUE)
range(matriz_beta_inicial, finite = TRUE)
# evaluar los valores ausentes y la variabilidad inicial
varianzas_iniciales <- matrixStats::rowVars(matriz_m_inicial)
resumen_inicial <- tibble(
  n_samples = ncol(matriz_m_inicial),
  n_cpg_input = nrow(matriz_m_inicial),
  n_missing_values = sum(is.na(matriz_m_inicial)),
  n_infinite_values = sum(is.infinite(matriz_m_inicial)),
  n_probes_non_finite = sum(rowSums(!is.finite(matriz_m_inicial)) > 0),
  n_probes_zero_variance = sum(varianzas_iniciales == 0, na.rm = TRUE),
  n_probes_invalid_variance = sum(!is.finite(varianzas_iniciales))
)
print(resumen_inicial, width = Inf)
guardar_tabla(resumen_inicial, "03_initial_methylation_qc_n29.csv")
# 3. documentar la procedencia de las sondas y el preprocesamiento original
# recuperar la anotacion completa de las plataformas originales
tabla_gpl450k <- GEOquery::Table(GEOquery::getGEO("GPL13534"))
tabla_gplepic <- GEOquery::Table(GEOquery::getGEO("GPL21145"))
stopifnot("ID" %in% names(tabla_gpl450k), "ID" %in% names(tabla_gplepic))
ids_450k <- unique(tabla_gpl450k$ID[grepl("^cg[0-9]+$", tabla_gpl450k$ID)])
ids_epic <- unique(tabla_gplepic$ID[grepl("^cg[0-9]+$", tabla_gplepic$ID)])
ids_compartidos <- intersect(ids_450k, ids_epic)
# recuperar los datos procesados de geo para las muestras seleccionadas
geodir <- "data/dna_methylation/geo_processed"
dir.create(geodir, recursive = TRUE, showWarnings = FALSE)
recuperar_gsm <- function(gsm) {
  objeto <- GEOquery::getGEO(gsm, destdir = geodir)
  tabla <- GEOquery::Table(objeto)
  stopifnot(all(c("ID_REF", "VALUE") %in% names(tabla)), !anyDuplicated(tabla$ID_REF))
  list(metadata = GEOquery::Meta(objeto),
    values = tibble(cpg_id = as.character(tabla$ID_REF), mvalue = as.numeric(tabla$VALUE)))}
datos_geo <- purrr::map(manifest$methylation_gsm, recuperar_gsm)
names(datos_geo) <- manifest$methylation_gsm
# comprobar la plataforma de cada muestra
plataformas_geo <- purrr::imap_dfr(datos_geo, function(objeto, gsm) {
  tibble(
    methylation_gsm = gsm,
    platform = paste(objeto$metadata$platform_id, collapse = "; "),
    n_probes = nrow(objeto$values),
    n_missing = sum(is.na(objeto$values$mvalue)),
    n_non_finite = sum(!is.finite(objeto$values$mvalue)))})
print(plataformas_geo, n = Inf)
stopifnot(all(plataformas_geo$platform == "GPL13534"))
guardar_tabla(plataformas_geo, "provenance_geo_sample_summary_n29.csv")
# recuperar las descripciones originales del procesamiento
procesamiento_geo <- purrr::imap_dfr(datos_geo, function(objeto, gsm) {
  tibble(methylation_gsm = gsm, processing = paste(objeto$metadata$data_processing, collapse = " | "))})
procesamiento_unico <- procesamiento_geo |>
  dplyr::distinct(processing)
print(procesamiento_unico, width = Inf)
guardar_tabla(procesamiento_geo, "provenance_original_geo_processing_n29.csv")
writeLines(procesamiento_unico$processing, file.path(tabdir, "provenance_original_geo_processing.txt"))
# identificar las sondas publicadas en geo
ids_geo_lista <- purrr::map(datos_geo, function(x) x$values$cpg_id)
ids_geo_union <- Reduce(union, ids_geo_lista)
ids_geo_comunes <- Reduce(intersect, ids_geo_lista)
ids_locales_n31 <- rownames(matriz_m_n31)
ids_locales_n29 <- rownames(matriz_m_inicial)
# comprobar la concordancia entre las muestras de geo
todas_sondas_identicas <- all(vapply(ids_geo_lista, function(x) setequal(x, ids_geo_comunes), logical(1)))
todas_sondas_identicas
# reconstruir la matriz directamente desde geo
matriz_geo <- vapply(datos_geo, function(objeto) {
  objeto$values$mvalue[match(ids_geo_comunes, objeto$values$cpg_id)]
}, numeric(length(ids_geo_comunes)))
rownames(matriz_geo) <- ids_geo_comunes
colnames(matriz_geo) <- manifest$methylation_gsm
stopifnot(ncol(matriz_geo) == 29, identical(colnames(matriz_geo), manifest$methylation_gsm))
dim(matriz_geo)
# identificar las sondas ausentes en la matriz local
sondas_ausentes <- setdiff(ids_geo_union, ids_locales_n31)
sondas_adicionales <- setdiff(ids_locales_n31, ids_geo_union)
print(sondas_ausentes)
print(sondas_adicionales)
# evaluar si las sondas ausentes contienen valores invalidos
sondas_ausentes_comunes <- intersect(sondas_ausentes, rownames(matriz_geo))
auditoria_ausentes <- tibble(
  cpg_id = sondas_ausentes_comunes,
  n_missing = rowSums(is.na(matriz_geo[sondas_ausentes_comunes, , drop = FALSE])),
  n_non_finite = rowSums(!is.finite(matriz_geo[sondas_ausentes_comunes, , drop = FALSE])),
  variance_m = matrixStats::rowVars(matriz_geo[sondas_ausentes_comunes, , drop = FALSE]))
print(auditoria_ausentes, n = Inf)
guardar_tabla(auditoria_ausentes, "provenance_missing_local_probes_n29.csv")
# comprobar si los valores locales corresponden a los valores publicados
ids_comparacion <- intersect(rownames(matriz_geo), rownames(matriz_m_inicial))
geo_comparacion <- matriz_geo[ids_comparacion, manifest$methylation_gsm, drop = FALSE]
local_comparacion <- matriz_m_inicial[ids_comparacion, manifest$methylation_gsm, drop = FALSE]
concordancia_valores <- all.equal(geo_comparacion, local_comparacion, tolerance = 1e-8)
print(concordancia_valores)
# resumir la procedencia de las sondas
resumen_procedencia <- tibble(
  stage = c(
    "Illumina 450K platform CpG IDs",
    "Illumina EPIC platform CpG IDs",
    "CpG IDs shared between platforms",
    "Original publication after preprocessing",
    "Public GEO CpG union",
    "Public GEO CpGs shared across selected samples",
    "Local processed matrix n31",
    "Local processed matrix subset to n29"),
  n_cpg = c(
    length(ids_450k),
    length(ids_epic),
    length(ids_compartidos),
    398186,
    length(ids_geo_union),
    length(ids_geo_comunes),
    length(ids_locales_n31),
    length(ids_locales_n29)),
  source = c(
    "GPL13534 annotation",
    "GPL21145 annotation",
    "Intersection of GEO platform annotations",
    "Magnaye et al. (2022)",
    "GSE201872 sample tables",
    "GSE201872 sample tables",
    "Existing local RDS",
    "Final paired cohort"))
print(resumen_procedencia, n = Inf, width = Inf)
guardar_tabla(resumen_procedencia, "provenance_probe_counts_n29.csv")
# documentar la presencia de cada sonda en las diferentes fuentes
auditoria_procedencia <- tibble(
  cpg_id = Reduce(union, list(ids_450k, ids_epic, ids_geo_union, ids_locales_n31))) |>
  dplyr::mutate(
    on_450k = cpg_id %in% ids_450k,
    on_epic = cpg_id %in% ids_epic,
    shared_platforms = on_450k & on_epic,
    present_in_geo = cpg_id %in% ids_geo_union,
    present_in_all_selected_geo_samples = cpg_id %in% ids_geo_comunes,
    present_in_local_n31 = cpg_id %in% ids_locales_n31,
    present_in_local_n29 = cpg_id %in% ids_locales_n29)
# documentar los filtros originales y los filtros adicionales
historial_filtrado <- tibble::tribble(~criterion, ~original_study, ~current_analysis,
  "450K and EPIC platform harmonization",
  "Documented: combineArrays",
  "Verify shared CpG IDs",
  "Sex chromosome removal",
  "Documented: chromosomes X and Y excluded",
  "Verify genomic annotation",
  "Cross-reactive probe removal",
  "Documented: rmSNPandCH",
  "Inherited; not independently reproduced",
  "SNP-associated probe removal",
  "Documented: distance within 2 nucleotides; MAF > 0.05",
  "Inherited; not independently reproduced",
  "Detection p-value filtering",
  "Documented: p > 0.01 in more than 10% of samples",
  "Recalculate using raw IDAT files",
  "Background correction",
  "Documented",
  "Retain original processed values",
  "ssNoob normalization",
  "Documented",
  "Retain original processed values",
  "Chip effect correction",
  "ComBat described in publication",
  "Status of public M-values requires verification",
  "Reduction to publicly available GEO probes",
  "Exact selection criterion not established",
  "Document discrepancy without assuming exclusion reasons",
  "Zero-variance filtering",
  "Not explicitly documented",
  "Apply to final paired cohort",
  "Minimum raw intensity filtering",
  "No separate threshold documented",
  "Evaluate detection above background and invalid intensities",
  "Bead-count filtering",
  "Not explicitly documented",
  "Not applied in the current workflow",
  "Non-finite M-values",
  "Previous local filtering requires verification",
  "Explicitly verify and exclude",
  "Low biological methylation",
  "No separate filter established",
  "Do not exclude based only on low beta values")
print(historial_filtrado, n = Inf, width = Inf)
guardar_tabla(historial_filtrado, "provenance_filtering_history.csv")
# caracterizar la distribucion genomica de las sondas disponibles
anotacion_procedencia <- tabla_gpl450k |>
  dplyr::select(ID, CHR, MAPINFO, UCSC_RefGene_Name, UCSC_RefGene_Group, Relation_to_UCSC_CpG_Island) |>
  dplyr::distinct(ID, .keep_all = TRUE) |>
  dplyr::rename(cpg_id = ID) |>
  dplyr::filter(cpg_id %in% ids_450k) |>
  dplyr::mutate(
    present_in_geo = cpg_id %in% ids_geo_union,
    present_in_local = cpg_id %in% ids_locales_n29)
# verificar la presencia de sondas en cromosomas sexuales
sondas_sexuales <- anotacion_procedencia |> dplyr::filter(present_in_local, CHR %in% c("X", "Y", "chrX", "chrY"))
print(sondas_sexuales)
# comparar la distribucion por cromosoma
grupos_sondas <- list(
  "450K platform" = ids_450k,
  "Public GEO data" = ids_geo_union,
  "Local n29 input" = ids_locales_n29)
distribucion_chr <- purrr::imap_dfr(grupos_sondas, function(ids, grupo) {
  anotacion_procedencia |>
    dplyr::filter(cpg_id %in% ids) |>
    dplyr::count(CHR, name = "n_cpg") |>
    dplyr::mutate(probe_set = grupo, percentage = 100 * n_cpg / sum(n_cpg))})
guardar_tabla(distribucion_chr, "provenance_chromosome_distribution.csv")
# comparar la distribucion respecto a las islas cpg
distribucion_islas <- purrr::imap_dfr(grupos_sondas, function(ids, grupo) {
  anotacion_procedencia |>
    dplyr::filter(cpg_id %in% ids) |>
    dplyr::mutate(
      cpg_context = dplyr::if_else(is.na(Relation_to_UCSC_CpG_Island) | Relation_to_UCSC_CpG_Island == "", "Unannotated / open sea", Relation_to_UCSC_CpG_Island)
    ) |>
    dplyr::count(cpg_context, name = "n_cpg") |>
    dplyr::mutate(probe_set = grupo, percentage = 100 * n_cpg / sum(n_cpg))})
guardar_tabla(distribucion_islas, "provenance_cpg_island_distribution.csv")
p_islas <- ggplot(distribucion_islas, aes(cpg_context, percentage, fill = probe_set)) +
  geom_col(position = "dodge", width = 0.75) +
  scale_fill_manual(values = c("450K platform" = "grey65", "Public GEO data" = "#67A58B", "Local n29 input" = "#315C96")) +
  labs(title = "Genomic context of available methylation probes", subtitle = "Comparison of the original platform and publicly available probe sets", x = NULL, y = "CpG probes (%)", fill = "Probe set") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
print(p_islas)
guardar_figura(p_islas, "00_provenance_cpg_island_distribution_n29", 12, 7)
# comparar la distribucion respecto a las regiones genicas
distribucion_genes <- purrr::imap_dfr(grupos_sondas, function(ids, grupo) {
  anotacion_procedencia |>
    dplyr::filter(cpg_id %in% ids) |>
    dplyr::mutate(gene_region = dplyr::if_else(is.na(UCSC_RefGene_Group) | UCSC_RefGene_Group == "", "Unannotated", UCSC_RefGene_Group)) |>
    tidyr::separate_longer_delim(gene_region, delim = ";") |>
    dplyr::distinct(cpg_id, gene_region) |>
    dplyr::count(gene_region, name = "n_cpg") |>
    dplyr::mutate(probe_set = grupo, percentage = 100 * n_cpg / sum(anotacion_procedencia$cpg_id %in% ids))})
guardar_tabla(distribucion_genes, "provenance_gene_region_distribution.csv")
p_regiones <- ggplot(distribucion_genes, aes(gene_region, percentage, fill = probe_set)) +
  geom_col(position = "dodge", width = 0.75) +
  scale_fill_manual(values = c("450K platform" = "grey65", "Public GEO data" = "#67A58B", "Local n29 input" = "#315C96")) +
  labs(title = "Gene-associated distribution of methylation probes", subtitle = "Platform coverage compared with the available processed data", x = NULL, y = "CpG probes annotated to each region (%)", fill = "Probe set", caption = "Individual CpGs can be annotated to multiple gene regions; percentages may sum to more than 100%.") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
print(p_regiones)
guardar_figura(p_regiones, "00_provenance_gene_region_distribution_n29", 12, 7)
# 4. recuperar los archivos idat y evaluar la calidad tecnica
# comprobar la disponibilidad de los archivos originales
gsm_ejemplo <- manifest$methylation_gsm[1]
archivos_disponibles <- GEOquery::getGEOSuppFiles(gsm_ejemplo, fetch_files = FALSE)
print(archivos_disponibles)
# descargar exclusivamente los idat de la cohorte final
obtener_idat <- function(gsm) {
  directorio <- file.path(rawdir, gsm)
  dir.create(directorio, recursive = TRUE, showWarnings = FALSE)
  archivos <- list.files(directorio, pattern = "\\.idat(\\.gz)?$", full.names = TRUE)
  if (length(archivos) < 2) GEOquery::getGEOSuppFiles(gsm, makeDirectory = TRUE, baseDir = rawdir, fetch_files = TRUE, filter_regex = "\\.idat(\\.gz)?$")
  archivos <- list.files(directorio, pattern = "\\.idat(\\.gz)?$", full.names = TRUE)
  rojo <- archivos[grepl("_Red\\.idat(\\.gz)?$", archivos)]
  verde <- archivos[grepl("_Grn\\.idat(\\.gz)?$", archivos)]
  stopifnot(length(rojo) == 1, length(verde) == 1, all(file.size(c(rojo, verde)) > 0))
  base_rojo <- sub("_Red\\.idat(\\.gz)?$", "", rojo)
  base_verde <- sub("_Grn\\.idat(\\.gz)?$", "", verde)
  stopifnot(identical(base_rojo, base_verde))
  tibble(methylation_gsm = gsm, Basename = base_rojo, red_file = rojo, green_file = verde)}
archivos_idat <- purrr::map_dfr(manifest$methylation_gsm, obtener_idat)
stopifnot(nrow(archivos_idat) == 29, !anyDuplicated(archivos_idat$Basename), identical(archivos_idat$methylation_gsm, manifest$methylation_gsm))
print(archivos_idat, n = Inf)
guardar_tabla(archivos_idat, "04_idat_file_manifest_n29.csv")
# importar las intensidades originales
rgset <- minfi::read.metharray(basenames = archivos_idat$Basename, extended = FALSE, force = FALSE)
stopifnot(ncol(rgset) == 29, identical(basename(colnames(rgset)), basename(archivos_idat$Basename)))
colnames(rgset) <- archivos_idat$methylation_gsm
plataforma <- Biobase::annotation(rgset)
print(plataforma)
stopifnot(unname(plataforma["array"]) == "IlluminaHumanMethylation450k")
# calcular los detection p-values respecto al ruido de fondo
detection_p <- minfi::detectionP(rgset, type = "m+u")
detection_p <- detection_p[, manifest$methylation_gsm, drop = FALSE]
stopifnot(identical(colnames(detection_p), manifest$methylation_gsm), !anyDuplicated(rownames(detection_p)))
dim(detection_p)
# obtener las intensidades sin normalizacion
mset_raw <- minfi::preprocessRaw(rgset)
intensidad_m <- minfi::getMeth(mset_raw)
intensidad_u <- minfi::getUnmeth(mset_raw)
intensidad_m <- intensidad_m[, manifest$methylation_gsm, drop = FALSE]
intensidad_u <- intensidad_u[, manifest$methylation_gsm, drop = FALSE]
stopifnot(identical(dimnames(intensidad_m), dimnames(intensidad_u)))
intensidad_total <- intensidad_m + intensidad_u
dim(intensidad_total)
# evaluar la calidad tecnica por muestra
probes_array <- grepl("^cg[0-9]+$", rownames(detection_p))
fallos_detection <- !is.finite(detection_p) | detection_p > umbral_detection
qc_muestras <- tibble(methylation_gsm = colnames(detection_p), n_cpg_array = sum(probes_array), n_failed_detection = colSums(fallos_detection[probes_array, , drop = FALSE]), failed_detection_pct = 100 * colMeans(fallos_detection[probes_array, , drop = FALSE]), median_methylated_intensity = matrixStats::colMedians(intensidad_m, na.rm = TRUE), median_unmethylated_intensity = matrixStats::colMedians(intensidad_u, na.rm = TRUE), median_total_intensity = matrixStats::colMedians(intensidad_total, na.rm = TRUE)) |>
  dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group, recruitment_source, batch), by = "methylation_gsm") |>
  dplyr::mutate(qc_status = if_else(failed_detection_pct <= 100 * max_fallo_muestra & is.finite(median_methylated_intensity) & median_methylated_intensity > 0 & is.finite(median_unmethylated_intensity) & median_unmethylated_intensity > 0, "Pass", "Review"))
print(qc_muestras, n = Inf, width = Inf)
guardar_tabla(qc_muestras, "05_raw_methylation_sample_qc_n29.csv")
# visualizar la deteccion por muestra
p_detection <- ggplot(qc_muestras, aes(forcats::fct_reorder(methylation_gsm, failed_detection_pct), failed_detection_pct, fill = rnaseq_group)) + geom_col(width = 0.75) + geom_hline(yintercept = 100 * max_fallo_muestra, linetype = "dashed", color = "grey35") + scale_fill_manual(values = colores) + labs(title = "DNA methylation sample quality", subtitle = "Raw Illumina 450K IDAT files | n = 29", x = NULL, y = "Failed CpG detection (%)", fill = "Clinical group", caption = "Failed detection: detection p-value > 0.01 or non-finite value. Dashed line: 5% sample review threshold.") + theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 60, hjust = 1))
print(p_detection)
guardar_figura(p_detection, "01_sample_detection_quality_n29", 12, 6)
# visualizar las intensidades originales
p_intensidad <- ggplot(qc_muestras, aes(log2(median_unmethylated_intensity), log2(median_methylated_intensity), color = rnaseq_group, shape = recruitment_source)) + geom_point(size = 3) + ggrepel::geom_text_repel(aes(label = methylation_gsm), size = 2.5, max.overlaps = 10, seed = 123, show.legend = FALSE) + scale_color_manual(values = colores) + labs(title = "Raw methylation signal intensities", subtitle = "Median methylated and unmethylated intensities per sample", x = "log2 median unmethylated intensity", y = "log2 median methylated intensity", color = "Clinical group", shape = "Recruitment cohort") + theme_classic(base_size = 12)
print(p_intensidad)
guardar_figura(p_intensidad, "02_raw_sample_intensity_qc_n29", 10, 7)
# comprobar la correspondencia con las sondas procesadas
resumen_correspondencia <- tibble(n_cpg_processed = nrow(matriz_m_inicial), n_cpg_raw = sum(probes_array), n_processed_in_detection = sum(rownames(matriz_m_inicial) %in% rownames(detection_p)), n_processed_in_intensity = sum(rownames(matriz_m_inicial) %in% rownames(intensidad_total)), n_processed_in_both = sum(rownames(matriz_m_inicial) %in% intersect(rownames(detection_p), rownames(intensidad_total))))
print(resumen_correspondencia, width = Inf)
guardar_tabla(resumen_correspondencia, "provenance_raw_processed_overlap_n29.csv")
# conservar la informacion tecnica para reproducir el filtrado
saveRDS(detection_p, file.path(outdir, "methylation_detection_pvalues_n29.rds"))
# detener el analisis si alguna muestra requiere revision
if (any(qc_muestras$qc_status != "Pass")) {
  print(qc_muestras |> dplyr::filter(qc_status != "Pass"), width = Inf)
  stop("Methylation sample QC requires review. No samples have been automatically excluded.")}
# 5. filtrar las sondas de metilacion
# comprobar la correspondencia entre las sondas procesadas y los idat
ids_iniciales <- rownames(matriz_m_inicial)
ids_comunes <- ids_iniciales[ids_iniciales %in% rownames(detection_p) & ids_iniciales %in% rownames(intensidad_total)]
stopifnot(length(ids_comunes) > 0, all(qc_muestras$qc_status == "Pass"))
detection_comun <- detection_p[ids_comunes, manifest$methylation_gsm, drop = FALSE]
intensidad_comun <- intensidad_total[ids_comunes, manifest$methylation_gsm, drop = FALSE]
stopifnot(identical(dimnames(detection_comun), dimnames(intensidad_comun)), identical(colnames(detection_comun), colnames(matriz_m_inicial)))
# resumir la calidad tecnica por sonda
qc_sondas_raw <- tibble(cpg_id = ids_comunes, n_failed_detection = rowSums(!is.finite(detection_comun) | detection_comun > umbral_detection), failed_detection_fraction = rowMeans(!is.finite(detection_comun) | detection_comun > umbral_detection), median_detection_p = matrixStats::rowMedians(detection_comun, na.rm = TRUE), max_detection_p = matrixStats::rowMaxs(detection_comun, na.rm = TRUE), median_total_intensity = matrixStats::rowMedians(intensidad_comun, na.rm = TRUE), min_total_intensity = matrixStats::rowMins(intensidad_comun, na.rm = TRUE), invalid_intensity_values = rowSums(!is.finite(intensidad_comun) | intensidad_comun <= 0))
# integrar los criterios de calidad sin utilizar el grupo clinico
qc_sondas <- tibble(cpg_id = ids_iniciales, n_non_finite_mvalues = rowSums(!is.finite(matriz_m_inicial)), variance_m = matrixStats::rowVars(matriz_m_inicial), mean_beta = rowMeans(matriz_beta_inicial, na.rm = TRUE), variance_beta = matrixStats::rowVars(matriz_beta_inicial)) |>
  dplyr::left_join(qc_sondas_raw, by = "cpg_id") |>
  dplyr::mutate(available_in_raw = cpg_id %in% ids_comunes, pass_detection = available_in_raw & !is.na(failed_detection_fraction) & failed_detection_fraction <= max_fallo_sonda, pass_intensity = available_in_raw & !is.na(invalid_intensity_values) & invalid_intensity_values == 0, pass_finite = n_non_finite_mvalues == 0, pass_variance = is.finite(variance_m) & variance_m > 0, retained = pass_detection & pass_intensity & pass_finite & pass_variance) |>
  dplyr::mutate(exclusion_reason = dplyr::case_when(!available_in_raw ~ "Not available in raw array", !pass_detection ~ "Insufficient detection above background", !pass_intensity ~ "Invalid raw intensity", !pass_finite ~ "Non-finite M-values", !pass_variance ~ "Zero or invalid variance", TRUE ~ "Retained"))
stopifnot(!anyNA(qc_sondas$retained), !anyDuplicated(qc_sondas$cpg_id))
# resumir las exclusiones por criterio
resumen_exclusiones <- qc_sondas |> dplyr::count(exclusion_reason, name = "n_cpg") |> dplyr::mutate(percentage = 100 * n_cpg / nrow(qc_sondas))
resumen_filtrado <- tibble(filtering_step = c("Input processed CpG probes", "Available in raw array", "Reliable detection in all samples", "Valid raw intensities", "Finite M-values", "Positive variance"), n_remaining = c(nrow(qc_sondas), sum(qc_sondas$available_in_raw), sum(qc_sondas$available_in_raw & qc_sondas$pass_detection), sum(qc_sondas$available_in_raw & qc_sondas$pass_detection & qc_sondas$pass_intensity), sum(qc_sondas$available_in_raw & qc_sondas$pass_detection & qc_sondas$pass_intensity & qc_sondas$pass_finite), sum(qc_sondas$retained))) |>
  dplyr::mutate(n_removed = dplyr::lag(n_remaining, default = dplyr::first(n_remaining)) - n_remaining, retained_pct = 100 * n_remaining / dplyr::first(n_remaining))
print(resumen_exclusiones, n = Inf)
print(resumen_filtrado, n = Inf)
guardar_tabla(qc_sondas, "06_methylation_probe_qc_n29.csv")
guardar_tabla(resumen_exclusiones, "07_probe_exclusion_summary_n29.csv")
guardar_tabla(resumen_filtrado, "08_probe_filtering_summary_n29.csv")
# evaluar los fallos de cada criterio independientemente
resumen_criterios <- tibble(criterion = c("Unavailable in raw array", "Failed detection", "Invalid raw intensity", "Non-finite M-values", "Zero or invalid variance"), n_failed = c(sum(!qc_sondas$available_in_raw), sum(qc_sondas$available_in_raw & !qc_sondas$pass_detection), sum(qc_sondas$available_in_raw & !qc_sondas$pass_intensity), sum(!qc_sondas$pass_finite), sum(!qc_sondas$pass_variance))) |> dplyr::mutate(percentage = 100 * n_failed / nrow(qc_sondas))
print(resumen_criterios, n = Inf)
guardar_tabla(resumen_criterios, "08b_independent_probe_filtering_criteria_n29.csv")
# evaluar criterios alternativos de deteccion sin seleccionar por significancia
sensibilidad_detection <- purrr::map_dfr(c(0, 0.05, 0.10), function(umbral) tibble(max_failed_sample_fraction = umbral, n_cpg_retained = sum(qc_sondas$available_in_raw & !is.na(qc_sondas$failed_detection_fraction) & qc_sondas$failed_detection_fraction <= umbral & qc_sondas$pass_intensity & qc_sondas$pass_finite & qc_sondas$pass_variance)))
print(sensibilidad_detection)
guardar_tabla(sensibilidad_detection, "09_detection_threshold_sensitivity_n29.csv")
# construir las matrices definitivas
sondas_retenidas <- qc_sondas$cpg_id[qc_sondas$retained]
stopifnot(length(sondas_retenidas) > 0, !anyDuplicated(sondas_retenidas))
matriz_m <- matriz_m_inicial[sondas_retenidas, manifest$methylation_gsm, drop = FALSE]
matriz_beta <- plogis(matriz_m * log(2))
# verificar la matriz antes de los analisis estadisticos
stopifnot(ncol(matriz_m) == 29, nrow(matriz_m) == sum(qc_sondas$retained), identical(colnames(matriz_m), manifest$methylation_gsm), identical(rownames(matriz_m), sondas_retenidas), identical(dimnames(matriz_m), dimnames(matriz_beta)), all(is.finite(matriz_m)), all(is.finite(matriz_beta)), all(matrixStats::rowVars(matriz_m) > 0), all(matriz_beta >= 0 & matriz_beta <= 1))
dim(matriz_m)
saveRDS(matriz_m, file.path(outdir, "methylation_mvalues_filtered_n29.rds"))
saveRDS(matriz_beta, file.path(outdir, "methylation_beta_values_filtered_n29.rds"))
# integrar la procedencia y las decisiones finales de filtrado
auditoria_procedencia_final <- auditoria_procedencia |>
  dplyr::left_join(qc_sondas |> dplyr::select(cpg_id, available_in_raw, pass_detection, pass_intensity, pass_finite, pass_variance, retained, exclusion_reason), by = "cpg_id") |>
  dplyr::mutate(present_in_raw_array = cpg_id %in% rownames(detection_p), present_in_final_matrix = cpg_id %in% rownames(matriz_m), final_status = dplyr::case_when(present_in_final_matrix ~ "Retained for differential methylation", present_in_local_n29 ~ exclusion_reason, present_in_geo & !present_in_local_n29 ~ "Previously excluded from local matrix", shared_platforms & !present_in_geo ~ "Not available in public processed GEO data", !shared_platforms ~ "Not shared between platforms", TRUE ~ "Other"))
stopifnot(sum(auditoria_procedencia_final$present_in_final_matrix) == nrow(matriz_m))
guardar_tabla(auditoria_procedencia_final, "provenance_probe_audit_final_n29.csv")
resumen_procedencia_final <- auditoria_procedencia_final |> dplyr::count(final_status, name = "n_cpg")
print(resumen_procedencia_final, n = Inf)
guardar_tabla(resumen_procedencia_final, "provenance_final_probe_status_n29.csv")
# actualizar el historial de filtrado
historial_filtrado <- historial_filtrado |>
  dplyr::mutate(current_analysis = dplyr::case_when(criterion == "Zero-variance filtering" ~ sprintf("Verified and filtered: %d probes with zero or invalid variance", sum(!qc_sondas$pass_variance)), criterion == "Detection p-value filtering" ~ sprintf("Recalculated from raw IDAT; p <= %.2f in all samples", umbral_detection), criterion == "Minimum raw intensity filtering" ~ "Detection above negative-control background; non-positive and non-finite total intensities excluded", criterion == "Non-finite M-values" ~ sprintf("Verified: cg06027620 previously absent with 18 missing values; %d additional input probes with non-finite values", sum(!qc_sondas$pass_finite)), criterion == "Sex chromosome removal" ~ sprintf("Verified: %d annotated X/Y probes in local input", nrow(sondas_sexuales)), TRUE ~ current_analysis))
guardar_tabla(historial_filtrado, "provenance_filtering_history.csv")
# visualizar las etapas del filtrado
p_filtrado <- ggplot(resumen_filtrado, aes(forcats::fct_rev(factor(filtering_step, levels = filtering_step)), n_remaining)) + geom_col(fill = "#315C96", width = 0.65) + geom_text(aes(label = scales::comma(n_remaining)), hjust = -0.1, size = 3.5) + scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.18))) + coord_flip() + labs(title = "DNA methylation probe filtering", subtitle = "Sequential quality filters applied before statistical analysis", x = NULL, y = "Number of retained CpG probes") + theme_classic(base_size = 12)
print(p_filtrado)
guardar_figura(p_filtrado, "03_probe_filtering_summary_n29", 11, 6)
# visualizar las intensidades de las sondas retenidas y excluidas
datos_intensidad <- qc_sondas |> dplyr::filter(available_in_raw, is.finite(median_total_intensity), median_total_intensity > 0) |> dplyr::mutate(status = if_else(retained, "Retained", "Excluded"))
p_probe_intensity <- ggplot(datos_intensidad, aes(log2(median_total_intensity), color = status, fill = status)) + geom_density(alpha = 0.15, linewidth = 0.7) + scale_color_manual(values = c(Retained = "#315C96", Excluded = "#C76C59")) + scale_fill_manual(values = c(Retained = "#315C96", Excluded = "#C76C59")) + labs(title = "Probe intensity before and after quality filtering", subtitle = "Raw methylated + unmethylated fluorescence signal", x = "log2 median total intensity", y = "Probability density", color = NULL, fill = NULL, caption = "Probe detection is evaluated relative to negative-control background, rather than using a beta-value threshold.") + theme_classic(base_size = 12)
print(p_probe_intensity)
guardar_figura(p_probe_intensity, "04_probe_intensity_filtering_n29", 10, 6)
# comparar la variabilidad de las sondas
datos_varianza <- qc_sondas |> dplyr::filter(is.finite(variance_m), variance_m >= 0) |> dplyr::mutate(status = if_else(retained, "Retained", "Excluded"))
p_varianza <- ggplot(datos_varianza, aes(log10(variance_m + 1e-12), color = status, fill = status)) + geom_density(alpha = 0.15, linewidth = 0.7) + scale_color_manual(values = c(Retained = "#315C96", Excluded = "#C76C59")) + scale_fill_manual(values = c(Retained = "#315C96", Excluded = "#C76C59")) + labs(title = "CpG methylation variability", subtitle = "Between-participant variance of normalized M-values", x = "log10 variance + 10^-12", y = "Probability density", color = NULL, fill = NULL) + theme_classic(base_size = 12)
print(p_varianza)
guardar_figura(p_varianza, "05_probe_variance_filtering_n29", 10, 6)
# liberar los objetos grandes de intensidades crudas
rm(rgset, mset_raw, intensidad_m, intensidad_u, intensidad_total, intensidad_comun, detection_comun, fallos_detection)
invisible(gc())
# 6. evaluar las distribuciones de metilacion
# comparar las mismas sondas antes y despues del filtrado
set.seed(123)
probes_density <- sample(rownames(matriz_beta_inicial), min(n_probes_density, nrow(matriz_beta_inicial)))
probes_density_final <- intersect(probes_density, rownames(matriz_beta))
stopifnot(length(probes_density_final) > 0)
datos_beta_antes <- matriz_beta_inicial[probes_density, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column("cpg_id") |>
  tidyr::pivot_longer(-cpg_id, names_to = "methylation_gsm", values_to = "beta") |>
  dplyr::mutate(stage = "Before filtering")
datos_beta_despues <- matriz_beta[probes_density_final, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column("cpg_id") |>
  tidyr::pivot_longer(-cpg_id, names_to = "methylation_gsm", values_to = "beta") |>
  dplyr::mutate(stage = "After filtering")
datos_beta <- dplyr::bind_rows(datos_beta_antes, datos_beta_despues) |>
  dplyr::filter(is.finite(beta)) |>
  dplyr::left_join(manifest |> dplyr::select(methylation_gsm, rnaseq_group), by = "methylation_gsm") |>
  dplyr::mutate(stage = factor(stage, levels = c("Before filtering", "After filtering")))
p_beta <- ggplot(datos_beta, aes(beta, group = methylation_gsm, color = rnaseq_group)) +
  geom_density(alpha = 0.4, linewidth = 0.45) +
  facet_wrap(~stage, nrow = 1) +
  scale_color_manual(values = colores) +
  labs(title = "DNA methylation distributions before and after filtering", subtitle = sprintf("%s randomly selected input CpGs; %s retained | n = 29", length(probes_density), length(probes_density_final)), x = "Derived DNA methylation beta value", y = "Probability density", color = "Clinical group", caption = "Each curve represents one participant. Beta values were derived from the normalized M-values.") +
  theme_classic(base_size = 12)
print(p_beta)
guardar_figura(p_beta, "06_beta_distributions_before_after_n29", 13, 6)
# visualizar las distribuciones finales por muestra
p_box <- ggplot(datos_beta |> dplyr::filter(stage == "After filtering"), aes(methylation_gsm, beta, fill = rnaseq_group)) +
  geom_boxplot(width = 0.7, outlier.shape = NA) +
  scale_fill_manual(values = colores) +
  labs(title = "DNA methylation distributions across participants", subtitle = "Random subset of retained CpG probes | n = 29", x = NULL, y = "Derived DNA methylation beta value", fill = "Clinical group") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
print(p_box)
guardar_figura(p_box, "07_filtered_beta_boxplots_n29", 13, 6)
# resumir la calidad final de las matrices
qc_final <- tibble(
  n_samples = ncol(matriz_m),
  n_cpg_input = nrow(matriz_m_inicial),
  n_cpg_retained = nrow(matriz_m),
  n_cpg_removed = nrow(matriz_m_inicial) - nrow(matriz_m),
  retained_pct = 100 * nrow(matriz_m) / nrow(matriz_m_inicial),
  non_finite_values = sum(!is.finite(matriz_m)),
  zero_variance_probes = sum(matrixStats::rowVars(matriz_m) == 0),
  failed_detection_values = sum(!is.finite(detection_p[rownames(matriz_m), manifest$methylation_gsm, drop = FALSE]) | detection_p[rownames(matriz_m), manifest$methylation_gsm, drop = FALSE] > umbral_detection))
print(qc_final, width = Inf)
stopifnot(qc_final$non_finite_values == 0, qc_final$zero_variance_probes == 0, qc_final$failed_detection_values == 0)
guardar_tabla(qc_final, "10_final_methylation_qc_n29.csv")
# 7. evaluar la estructura global de la metilacion
# calcular el pca exclusivamente con la matriz filtrada
varianzas_cpg <- matrixStats::rowVars(matriz_m)
names(varianzas_cpg) <- rownames(matriz_m)
n_pca <- min(n_probes_pca, nrow(matriz_m))
stopifnot(n_pca >= 3)
probes_pca <- names(sort(varianzas_cpg, decreasing = TRUE))[seq_len(n_pca)]
pca_methyl <- prcomp(t(matriz_m[probes_pca, , drop = FALSE]), center = TRUE, scale. = FALSE)
varianza_methyl <- 100 * pca_methyl$sdev^2 / sum(pca_methyl$sdev^2)
pca_scores <- as.data.frame(pca_methyl$x[, 1:3, drop = FALSE]) |>
  tibble::rownames_to_column("methylation_gsm") |>
  dplyr::left_join(manifest, by = "methylation_gsm")
pca_varianza <- tibble(PC = paste0("PC", seq_along(varianza_methyl)), variance_explained_pct = varianza_methyl)
print(pca_varianza |> dplyr::slice_head(n = 10))
guardar_tabla(pca_scores, "11_methylation_pca_scores_n29.csv")
guardar_tabla(pca_varianza, "12_methylation_pca_variance_n29.csv")
saveRDS(pca_methyl, file.path(outdir, "methylation_pca_filtered_n29.rds"))
# visualizar la separacion por grupo clinico y cohorte
p_pca <- ggplot(pca_scores, aes(PC1, PC2, color = rnaseq_group, shape = recruitment_source)) +
  geom_point(size = 3.3) +
  scale_color_manual(values = colores) +
  labs(title = "Global DNA methylation variation", subtitle = sprintf("PCA of the %s most variable retained CpG probes | n = 29", scales::comma(n_pca)), x = sprintf("PC1 (%.1f%% variance explained)", varianza_methyl[1]), y = sprintf("PC2 (%.1f%% variance explained)", varianza_methyl[2]), color = "Clinical group", shape = "Recruitment cohort") +
  theme_classic(base_size = 12)
print(p_pca)
guardar_figura(p_pca, "08_methylation_pca_group_n29", 10, 7)
# visualizar el efecto potencial del batch
p_batch <- ggplot(pca_scores, aes(PC1, PC2, color = batch, shape = rnaseq_group)) +
  geom_point(size = 3.3) +
  labs(title = "DNA methylation PCA by processing batch", subtitle = "Filtered methylation M-values | n = 29", x = sprintf("PC1 (%.1f%% variance explained)", varianza_methyl[1]), y = sprintf("PC2 (%.1f%% variance explained)", varianza_methyl[2]), color = "Methylation batch", shape = "Clinical group") +
  theme_classic(base_size = 12)
print(p_batch)
guardar_figura(p_batch, "09_methylation_pca_batch_n29", 10, 7)
# evaluar las asociaciones exploratorias de los pcs con las covariables
variables_pca <- c("rnaseq_group", "recruitment_source", "batch", "age", "sex", "bal_eos_pct")
asociaciones_pca <- tidyr::expand_grid(PC = c("PC1", "PC2", "PC3"), variable = variables_pca) |>
  dplyr::mutate(result = purrr::map2(PC, variable, function(pc, variable) {
    if (dplyr::n_distinct(pca_scores[[variable]], na.rm = TRUE) < 2) return(tibble(r_squared = NA_real_, pvalue = NA_real_))
    modelo <- lm(reformulate(variable, response = pc), data = pca_scores)
    tabla <- anova(modelo)
    tibble(r_squared = summary(modelo)$r.squared, pvalue = tabla[1, "Pr(>F)"])
  })) |>
  tidyr::unnest(result) |>
  dplyr::mutate(padj = p.adjust(pvalue, method = "BH"))
print(asociaciones_pca, n = Inf)
guardar_tabla(asociaciones_pca, "13_methylation_pca_covariate_associations_n29.csv")
# evaluar la correlacion entre muestras
correlacion_muestras <- cor(matriz_m, method = "spearman")
stopifnot(all(is.finite(correlacion_muestras)))
guardar_tabla(as.data.frame(correlacion_muestras) |> tibble::rownames_to_column("methylation_gsm"), "14_methylation_sample_correlation_n29.csv")
correlacion_long <- as.data.frame(correlacion_muestras) |>
  tibble::rownames_to_column("sample_1") |>
  tidyr::pivot_longer(-sample_1, names_to = "sample_2", values_to = "correlation") |>
  dplyr::mutate(sample_1 = factor(sample_1, levels = rev(manifest$methylation_gsm)), sample_2 = factor(sample_2, levels = manifest$methylation_gsm))
p_cor <- ggplot(correlacion_long, aes(sample_2, sample_1, fill = correlation)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "#315C96", limits = c(0, 1), oob = scales::squish) +
  labs(title = "DNA methylation sample correlation", subtitle = "Spearman correlation across all retained CpG probes", x = NULL, y = NULL, fill = "Spearman rho") +
  coord_fixed() +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
print(p_cor)
guardar_figura(p_cor, "10_methylation_sample_correlation_n29", 11, 10)
# 8. resumir el control de calidad
tabla_filtrado <- resumen_filtrado |>
  dplyr::transmute(
    Step = filtering_step,
    `Retained CpGs` = n_remaining,
    `Removed CpGs` = n_removed,
    `Retained (%)` = round(retained_pct, 2))
guardar_tabla_jpg(tabla_filtrado, "16_probe_filtering_summary_n29", 12)
tabla_qc <- qc_final |>
  tidyr::pivot_longer(everything(), names_to = "metric", values_to = "value") |>
  dplyr::mutate(metric = stringr::str_replace_all(metric, "_", " "), value = round(value, 2))
guardar_tabla_jpg(tabla_qc, "17_final_methylation_qc_n29", 9)
print(qc_final, width = Inf)
print(resumen_filtrado, n = Inf)


# exportar las tablas adicionales del control de calidad
guardar_tabla_jpg(resumen_procedencia, "18_probe_provenance_counts_n29", ancho = 14, titulo = "DNA methylation probe provenance")

guardar_tabla_jpg(historial_filtrado, "19_probe_filtering_history_n29", ancho = 16, titulo = "DNA methylation filtering history")

guardar_tabla_jpg(resumen_procedencia_final, "20_final_probe_provenance_n29", ancho = 13, titulo = "Final methylation probe provenance")

guardar_tabla_jpg(resumen_criterios, "21_independent_probe_filtering_criteria_n29", ancho = 12, titulo = "Independent probe filtering criteria")

guardar_tabla_jpg(sensibilidad_detection, "22_detection_threshold_sensitivity_n29", ancho = 12, titulo = "Sensitivity to detection P-value filtering", nota = "Comparison of retained probe counts; differential methylation models were not refitted.")

guardar_tabla_jpg(pca_varianza, "23_methylation_pca_variance_n29", ancho = 10, titulo = "DNA methylation principal component variance")

guardar_tabla_jpg(asociaciones_pca |> dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3))), "24_methylation_pca_covariate_associations_n29", ancho = 13, titulo = "Associations between methylation PCs and clinical covariates")
