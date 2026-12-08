# 1. preparar el entorno y cargar los datos
library(tidyverse)
library(MultiAssayExperiment)
library(SummarizedExperiment)
library(DESeq2)
library(limma)
library(matrixStats)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(GO.db)
library(ggrepel)
library(gridExtra)
library(scales)

# definir los directorios
# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

qcdir <- "results/dna_methylation/qc"
dmdir <- "results/dna_methylation/differential_methylation"
rnadir <- "results/gene_expression"
outdir <- "results/multiomics_integration"
tabdir <- file.path(outdir, "tables")
figdir <- file.path(outdir, "figures")
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# definir los parametros del analisis
set.seed(123)
umbral_fdr <- 0.05
umbral_fdr_exp <- 0.10
regiones_promotor <- c("TSS200", "TSS1500")
genes_interes <- c("CLCA1", "CST1", "CEACAM21")
colores <- c(Control = "#C76C59", Asthma = "#315C96")
colores_modelos <- c("Primary model" = "#315C96", "BAL-adjusted model" = "#67A58B", "Age/sex-adjusted model" = "#9870B0")
colores_cuadrantes <- c("Higher methylation / Lower expression" = "#315C96", "Lower methylation / Higher expression" = "#C76C59", "Higher methylation / Higher expression" = "#9870B0", "Lower methylation / Lower expression" = "#67A58B", "Zero effect" = "grey70")

# definir las funciones de exportacion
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

# cargar los metadatos de la cohorte final
manifest <- readr::read_csv("data/metadata/multiomics_sample_manifest_n29_qc.csv", show_col_types = FALSE) |> dplyr::mutate(geo_id = as.character(geo_id), srr = as.character(srr), rnaseq_gsm = as.character(rnaseq_gsm), methylation_gsm = as.character(methylation_gsm), rnaseq_group = factor(rnaseq_group, levels = c("Control", "Asthma")), recruitment_source = factor(recruitment_source), sex = factor(sex), age = as.numeric(age), bal_eos_pct = as.numeric(bal_eos_pct), batch = factor(batch))
variables_requeridas <- c("geo_id", "srr", "rnaseq_gsm", "methylation_gsm", "rnaseq_group", "recruitment_source", "age", "sex", "bal_eos_pct")
stopifnot(nrow(manifest) == 29, !anyNA(manifest[, variables_requeridas]), !anyDuplicated(manifest$geo_id), !anyDuplicated(manifest$srr), !anyDuplicated(manifest$rnaseq_gsm), !anyDuplicated(manifest$methylation_gsm), all(is.finite(manifest$age)), all(is.finite(manifest$bal_eos_pct)))
table(manifest$rnaseq_group)
table(manifest$recruitment_source, manifest$rnaseq_group)

# cargar las matrices de metilacion filtradas
matriz_m <- readRDS(file.path(qcdir, "methylation_mvalues_filtered_n29.rds"))
matriz_beta <- readRDS(file.path(qcdir, "methylation_beta_values_filtered_n29.rds"))
anotacion_cpg <- readr::read_csv(file.path(dmdir, "tables", "24_cpg_platform_annotation_n29.csv"), show_col_types = FALSE)
stopifnot(identical(dim(matriz_m), c(61080L, 29L)), identical(dimnames(matriz_m), dimnames(matriz_beta)), setequal(colnames(matriz_m), manifest$methylation_gsm), all(is.finite(matriz_m)), all(is.finite(matriz_beta)), all(matriz_beta >= 0 & matriz_beta <= 1), all(matrixStats::rowVars(matriz_m) > 0), !anyDuplicated(anotacion_cpg$cpg_id), all(rownames(matriz_m) %in% anotacion_cpg$cpg_id))
stopifnot(isTRUE(all.equal(matriz_beta, plogis(matriz_m * log(2)), tolerance = 1e-8)))
dim(matriz_m)
dim(matriz_beta)

# cargar el objeto transcriptomico de la cohorte final
dds <- readRDS(file.path(rnadir, "dds_fitted_primary_n29.rds"))
stopifnot(inherits(dds, "DESeqDataSet"), ncol(dds) == 29, !anyDuplicated(colnames(dds)))

# transformar la expresion para las asociaciones individuales
vst_rna <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
matriz_vst <- SummarizedExperiment::assay(vst_rna)
rownames(matriz_vst) <- sub("\\.[0-9]+$", "", rownames(matriz_vst))
stopifnot(!anyDuplicated(rownames(matriz_vst)), all(is.finite(matriz_vst)))
dim(matriz_vst)

# cargar los resultados originales de expresion diferencial
archivos_rna <- c("Primary model" = "06_deseq2_primary_n29.csv", "BAL-adjusted model" = "07_deseq2_bal_adjusted_n29.csv", "Age/sex-adjusted model" = "08_deseq2_age_sex_adjusted_n29.csv")
stopifnot(all(file.exists(file.path(rnadir, archivos_rna))))
resultados_rna_originales <- purrr::map(archivos_rna, function(archivo) readr::read_csv(file.path(rnadir, archivo), show_col_types = FALSE))

# conservar la anotacion utilizada en el analisis transcriptomico
estandarizar_rna <- function(datos, nombre) {
  stopifnot(all(c("ensembl_id", "gene_symbol", "log2FoldChange", "pvalue", "padj") %in% names(datos)))
  tibble(gene_id = sub("\\.[0-9]+$", "", datos$ensembl_id), gene_symbol = stringr::str_trim(datos$gene_symbol), log2fc_rna = datos$log2FoldChange, pvalue_rna = datos$pvalue, padj_rna = datos$padj, model = nombre)}
resultados_rna <- purrr::imap_dfr(resultados_rna_originales, estandarizar_rna)

# excluir identificadores ambiguos sin seleccionar por significancia
resultados_rna_validos <- resultados_rna |> dplyr::filter(!is.na(gene_id), gene_id != "", !is.na(gene_symbol), gene_symbol != "", !grepl("^ENSG", gene_symbol), is.finite(log2fc_rna)) |> dplyr::group_by(model, gene_symbol) |> dplyr::filter(dplyr::n() == 1) |> dplyr::ungroup() |> dplyr::group_by(model, gene_id) |> dplyr::filter(dplyr::n() == 1) |> dplyr::ungroup()
stopifnot(!anyDuplicated(resultados_rna_validos[, c("model", "gene_symbol")]), !anyDuplicated(resultados_rna_validos[, c("model", "gene_id")]))

# resumir la cobertura de los identificadores transcriptomicos
resumen_rna <- resultados_rna |> dplyr::group_by(model) |> dplyr::summarise(input_genes = dplyr::n(), input_significant = sum(padj_rna < umbral_fdr, na.rm = TRUE), .groups = "drop") |> dplyr::left_join(resultados_rna_validos |> dplyr::group_by(model) |> dplyr::summarise(mapped_genes = dplyr::n(), mapped_significant = sum(padj_rna < umbral_fdr, na.rm = TRUE), .groups = "drop"), by = "model") |> dplyr::mutate(excluded_genes = input_genes - mapped_genes)
print(resumen_rna, n = Inf, width = Inf)
guardar_tabla(resumen_rna, "01_rnaseq_gene_mapping_summary_n29.csv")

# 2. integrar las capas moleculares con multiassayexperiment
# identificar los nombres de las muestras transcriptomicas
columnas_muestras <- c("srr", "rnaseq_gsm", "geo_id")
columnas_validas <- columnas_muestras[purrr::map_lgl(columnas_muestras, function(columna) !anyDuplicated(manifest[[columna]]) && setequal(colnames(matriz_vst), manifest[[columna]]))]
stopifnot(length(columnas_validas) > 0)
columna_rna <- columnas_validas[1]

# construir los objetos de cada capa molecular
anotacion_ordenada <- anotacion_cpg[match(rownames(matriz_m), anotacion_cpg$cpg_id), ]
stopifnot(identical(rownames(matriz_m), anotacion_ordenada$cpg_id))
anotacion_rna <- resultados_rna_validos |> dplyr::filter(model == "Primary model") |> dplyr::select(gene_id, gene_symbol)
rna_rowdata <- S4Vectors::DataFrame(gene_id = rownames(matriz_vst), gene_symbol = anotacion_rna$gene_symbol[match(rownames(matriz_vst), anotacion_rna$gene_id)], row.names = rownames(matriz_vst))
se_rna <- SummarizedExperiment::SummarizedExperiment(assays = list(vst = matriz_vst), rowData = rna_rowdata)
se_methyl <- SummarizedExperiment::SummarizedExperiment(assays = list(M = matriz_m, Beta = matriz_beta), rowData = S4Vectors::DataFrame(as.data.frame(anotacion_ordenada), row.names = rownames(matriz_m)))

# crear la correspondencia entre participantes y muestras
mapa_muestras <- dplyr::bind_rows(tibble(assay = "RNAseq", primary = manifest$geo_id, colname = manifest[[columna_rna]]), tibble(assay = "Methylation", primary = manifest$geo_id, colname = manifest$methylation_gsm)) |> dplyr::mutate(assay = factor(assay, levels = c("RNAseq", "Methylation")))
stopifnot(!anyDuplicated(mapa_muestras[, c("assay", "primary")]), !anyDuplicated(mapa_muestras[, c("assay", "colname")]))

# organizar los metadatos compartidos
metadatos_mae <- S4Vectors::DataFrame(as.data.frame(manifest), row.names = manifest$geo_id)
experimentos <- MultiAssayExperiment::ExperimentList(list(RNAseq = se_rna, Methylation = se_methyl))

# construir el objeto multiomico
mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = experimentos, colData = metadatos_mae, sampleMap = S4Vectors::DataFrame(as.data.frame(mapa_muestras)))
mae <- MultiAssayExperiment::intersectColumns(mae)
stopifnot(nrow(SummarizedExperiment::colData(mae)) == 29, setequal(rownames(SummarizedExperiment::colData(mae)), manifest$geo_id))
methods::validObject(mae)
print(mae)
print(MultiAssayExperiment::sampleMap(mae))

# recuperar las matrices alineadas desde el objeto multiomico
manifest <- as.data.frame(SummarizedExperiment::colData(mae)) |> tibble::as_tibble()
mapa_mae <- as.data.frame(MultiAssayExperiment::sampleMap(mae))

extraer_matriz <- function(objeto, experimento, ensayo, participantes) {mapa <- as.data.frame(MultiAssayExperiment::sampleMap(objeto)) |> dplyr::filter(assay == experimento)
  matriz <- SummarizedExperiment::assay(MultiAssayExperiment::experiments(objeto)[[experimento]], ensayo)
  orden <- match(participantes, mapa$primary)
  stopifnot(!anyNA(orden), !anyDuplicated(mapa$primary))
  matriz <- matriz[, mapa$colname[orden], drop = FALSE]
  colnames(matriz) <- participantes
  matriz}

matriz_vst <- extraer_matriz(mae, "RNAseq", "vst", manifest$geo_id)
matriz_m <- extraer_matriz(mae, "Methylation", "M", manifest$geo_id)
matriz_beta <- extraer_matriz(mae, "Methylation", "Beta", manifest$geo_id)
anotacion_cpg <- as.data.frame(SummarizedExperiment::rowData(MultiAssayExperiment::experiments(mae)[["Methylation"]])) |> tibble::as_tibble()
stopifnot(identical(colnames(matriz_vst), colnames(matriz_m)), identical(dimnames(matriz_m), dimnames(matriz_beta)), identical(colnames(matriz_beta), manifest$geo_id), identical(rownames(matriz_beta), anotacion_cpg$cpg_id))

# resumir las dimensiones de los datos integrados
resumen_mae <- tibble(assay = c("RNA-seq", "DNA methylation"), features = c(nrow(matriz_vst), nrow(matriz_m)), matched_participants = c(ncol(matriz_vst), ncol(matriz_m)), asthma = sum(manifest$rnaseq_group == "Asthma"), control = sum(manifest$rnaseq_group == "Control"))
print(resumen_mae, width = Inf)
guardar_tabla(resumen_mae, "02_multiassay_experiment_summary_n29.csv")
guardar_tabla_jpg(resumen_mae |> dplyr::rename(Assay = assay, Features = features, Participants = matched_participants, Asthma = asthma, Control = control), "01_multiassay_experiment_summary_n29", 12)

# 3. identificar las sondas asociadas con promotores
columnas_requeridas <- c("cpg_id", "UCSC_RefGene_Name", "UCSC_RefGene_Group")
stopifnot(all(columnas_requeridas %in% names(anotacion_cpg)))

# separar las anotaciones conservando la correspondencia gen-region
anotacion_expandida <- anotacion_cpg |> dplyr::filter(!is.na(UCSC_RefGene_Name), UCSC_RefGene_Name != "", !is.na(UCSC_RefGene_Group), UCSC_RefGene_Group != "") |> dplyr::transmute(cpg_id, gene_symbol = stringr::str_split(UCSC_RefGene_Name, ";"), gene_region = stringr::str_split(UCSC_RefGene_Group, ";")) |> dplyr::mutate(n_genes = lengths(gene_symbol), n_regions = lengths(gene_region))

# identificar las anotaciones ambiguas
anotaciones_ambiguas <- anotacion_expandida |> dplyr::filter(n_genes != n_regions) |> dplyr::select(cpg_id, n_genes, n_regions)
guardar_tabla(anotaciones_ambiguas, "03_ambiguous_cpg_annotations_n29.csv")

# conservar las asociaciones verificables entre genes y regiones
anotacion_regiones <- anotacion_expandida |> dplyr::filter(n_genes == n_regions) |> dplyr::select(cpg_id, gene_symbol, gene_region) |> tidyr::unnest(c(gene_symbol, gene_region)) |> dplyr::mutate(gene_symbol = stringr::str_trim(gene_symbol), gene_region = stringr::str_trim(gene_region)) |> dplyr::filter(gene_symbol != "", cpg_id %in% rownames(matriz_beta)) |> dplyr::distinct(cpg_id, gene_symbol, gene_region)

# seleccionar las regiones promotoras
promotores <- anotacion_regiones |> dplyr::filter(gene_region %in% regiones_promotor)
stopifnot(nrow(promotores) > 0)

# eliminar las asociaciones duplicadas entre sondas y genes
mapeo_promotores <- promotores |> dplyr::distinct(cpg_id, gene_symbol)
stopifnot(!anyDuplicated(mapeo_promotores))

# resumir la cobertura de metilacion de los promotores
cobertura_promotores <- mapeo_promotores |> dplyr::count(gene_symbol, name = "n_promoter_cpg") |> dplyr::arrange(dplyr::desc(n_promoter_cpg))
resumen_promotores <- tibble(metric = c("Filtered CpG probes", "CpGs with gene and region annotation", "Promoter-associated CpGs", "Unique promoter CpG-gene pairs", "Genes with promoter CpGs", "Genes with one promoter CpG", "Genes with multiple promoter CpGs", "Ambiguous CpG annotations excluded"), value = c(nrow(matriz_beta), nrow(anotacion_expandida), dplyr::n_distinct(promotores$cpg_id), nrow(mapeo_promotores), nrow(cobertura_promotores), sum(cobertura_promotores$n_promoter_cpg == 1), sum(cobertura_promotores$n_promoter_cpg > 1), nrow(anotaciones_ambiguas)))
print(resumen_promotores, n = Inf)
guardar_tabla(promotores, "04_promoter_cpg_annotation_n29.csv")
guardar_tabla(mapeo_promotores, "05_unique_promoter_cpg_gene_mapping_n29.csv")
guardar_tabla(cobertura_promotores, "06_promoter_gene_coverage_n29.csv")
guardar_tabla(resumen_promotores, "07_promoter_annotation_summary_n29.csv")
guardar_tabla_jpg(resumen_promotores |> dplyr::rename(Metric = metric, Count = value), "02_promoter_annotation_summary_n29", 12)

# visualizar la cobertura de sondas por promotor
p_cobertura <- ggplot(cobertura_promotores, aes(n_promoter_cpg)) + geom_histogram(binwidth = 1, boundary = 0.5, fill = "#315C96", color = "white") + scale_y_continuous(labels = scales::comma) + labs(title = "Promoter methylation coverage", subtitle = "Number of retained TSS200 and TSS1500 CpGs per gene", x = "Promoter CpGs per gene", y = "Number of genes") + theme_classic(base_size = 12)
print(p_cobertura)
guardar_figura(p_cobertura, "03_promoter_cpg_coverage_n29", 10, 6)

# comprobar la cobertura de los genes candidatos
cobertura_promotores |> dplyr::filter(gene_symbol %in% genes_interes) |> print(n = Inf)

# 4. calcular la metilacion promedio por promotor y participante
sondas_por_gen <- split(mapeo_promotores$cpg_id, mapeo_promotores$gene_symbol)

# calcular el promedio de beta-values por gen
beta_promotores <- t(vapply(sondas_por_gen, function(ids) colMeans(matriz_beta[unique(ids), , drop = FALSE]), numeric(ncol(matriz_beta))))
colnames(beta_promotores) <- colnames(matriz_beta)
stopifnot(identical(colnames(beta_promotores), manifest$geo_id), !anyDuplicated(rownames(beta_promotores)), all(is.finite(beta_promotores)), all(beta_promotores >= 0 & beta_promotores <= 1))

# convertir los beta-values promedio a m-values
epsilon <- 1e-6
n_valores_limitados <- sum(beta_promotores < epsilon | beta_promotores > 1 - epsilon)
m_promotores <- beta_promotores
m_promotores[] <- qlogis(pmin(pmax(beta_promotores, epsilon), 1 - epsilon)) / log(2)

# excluir los promotores sin variabilidad
varianza_promotores <- matrixStats::rowVars(m_promotores)
promotores_validos <- is.finite(varianza_promotores) & varianza_promotores > 0
beta_promotores <- beta_promotores[promotores_validos, , drop = FALSE]
m_promotores <- m_promotores[promotores_validos, , drop = FALSE]
stopifnot(nrow(m_promotores) > 0, identical(dimnames(beta_promotores), dimnames(m_promotores)), all(is.finite(m_promotores)), all(matrixStats::rowVars(m_promotores) > 0))

# documentar las dimensiones de las matrices
resumen_matrices <- tibble(metric = c("Matched participants", "Valid promoter genes", "Zero or invalid variance promoters removed", "Genes represented by one CpG", "Genes represented by multiple CpGs", "Beta values bounded before M transformation"), value = c(ncol(beta_promotores), nrow(beta_promotores), sum(!promotores_validos), sum(cobertura_promotores$n_promoter_cpg[cobertura_promotores$gene_symbol %in% rownames(beta_promotores)] == 1), sum(cobertura_promotores$n_promoter_cpg[cobertura_promotores$gene_symbol %in% rownames(beta_promotores)] > 1), n_valores_limitados))
print(resumen_matrices, n = Inf)
guardar_tabla(resumen_matrices, "08_promoter_methylation_matrix_summary_n29.csv")

# incorporar las matrices derivadas al objeto multiomico
cobertura_ordenada <- cobertura_promotores[match(rownames(beta_promotores), cobertura_promotores$gene_symbol), ]
stopifnot(identical(cobertura_ordenada$gene_symbol, rownames(beta_promotores)))
se_promotores <- SummarizedExperiment::SummarizedExperiment(assays = list(Beta = beta_promotores, M = m_promotores), rowData = S4Vectors::DataFrame(as.data.frame(cobertura_ordenada), row.names = rownames(beta_promotores)))
experimentos_integrados <- MultiAssayExperiment::ExperimentList(list(RNAseq = MultiAssayExperiment::experiments(mae)[["RNAseq"]], Methylation = MultiAssayExperiment::experiments(mae)[["Methylation"]], Promoter = se_promotores))
mapa_integrado <- dplyr::bind_rows(mapa_mae |> dplyr::mutate(dplyr::across(everything(), as.character)), tibble(assay = "Promoter", primary = manifest$geo_id, colname = manifest$geo_id)) |> dplyr::mutate(assay = factor(assay, levels = names(experimentos_integrados)))
mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = experimentos_integrados, colData = SummarizedExperiment::colData(mae), sampleMap = S4Vectors::DataFrame(as.data.frame(mapa_integrado)))
methods::validObject(mae)

# recuperar las matrices desde el objeto integrado
beta_promotores <- extraer_matriz(mae, "Promoter", "Beta", manifest$geo_id)
m_promotores <- extraer_matriz(mae, "Promoter", "M", manifest$geo_id)
stopifnot(identical(colnames(m_promotores), colnames(matriz_vst)))

# guardar el objeto integrado y las matrices derivadas
saveRDS(mae, file.path(outdir, "multiassay_experiment_n29.rds"))
saveRDS(beta_promotores, file.path(outdir, "promoter_beta_values_n29.rds"))
saveRDS(m_promotores, file.path(outdir, "promoter_mvalues_n29.rds"))
guardar_tabla(as.data.frame(MultiAssayExperiment::sampleMap(mae)), "09_multiomics_sample_map_n29.csv")
print(mae)

# 5. analizar la metilacion diferencial a nivel de promotor
formulas_modelos <- list("Primary model" = ~ recruitment_source + rnaseq_group, "BAL-adjusted model" = ~ recruitment_source + bal_eos_pct + rnaseq_group, "Age/sex-adjusted model" = ~ recruitment_source + age + sex + rnaseq_group)
disenos <- purrr::map(formulas_modelos, function(formula) model.matrix(formula, data = manifest))

# verificar la estimabilidad de los modelos
diagnostico_modelos <- purrr::imap_dfr(disenos, function(diseno, nombre) tibble(model = nombre, samples = nrow(diseno), parameters = ncol(diseno), rank = qr(diseno)$rank, residual_df = nrow(diseno) - qr(diseno)$rank, full_rank = qr(diseno)$rank == ncol(diseno)))
stopifnot(all(diagnostico_modelos$full_rank), all(diagnostico_modelos$samples == ncol(m_promotores)), all(purrr::map_lgl(disenos, function(diseno) "rnaseq_groupAsthma" %in% colnames(diseno))))
print(diagnostico_modelos, width = Inf)
guardar_tabla(diagnostico_modelos, "10_promoter_model_diagnostics_n29.csv")

# calcular las diferencias descriptivas no ajustadas de beta-values
beta_asma <- rowMeans(beta_promotores[, manifest$rnaseq_group == "Asthma", drop = FALSE])
beta_control <- rowMeans(beta_promotores[, manifest$rnaseq_group == "Control", drop = FALSE])
diferencias_beta <- tibble(gene_symbol = rownames(beta_promotores), mean_beta_asthma = unname(beta_asma), mean_beta_control = unname(beta_control), delta_beta = unname(beta_asma - beta_control))

# ajustar los modelos mediante limma y empirical bayes
modelos_promotores <- purrr::map(disenos, function(diseno) limma::eBayes(limma::lmFit(m_promotores, diseno), robust = TRUE, trend = FALSE))

# extraer los efectos asociados con asma
resultados_promotores <- purrr::imap_dfr(modelos_promotores, function(modelo, nombre) limma::topTable(modelo, coef = "rnaseq_groupAsthma", number = Inf, adjust.method = "BH", sort.by = "P", confint = TRUE) |> tibble::rownames_to_column("gene_symbol") |> tibble::as_tibble() |> dplyr::rename(delta_m_promoter = logFC, pvalue_methylation = P.Value, padj_methylation = adj.P.Val, ci_low = CI.L, ci_high = CI.R) |> dplyr::left_join(diferencias_beta, by = "gene_symbol") |> dplyr::left_join(cobertura_promotores, by = "gene_symbol") |> dplyr::mutate(model = nombre))
stopifnot(!anyDuplicated(resultados_promotores[, c("model", "gene_symbol")]), all(is.finite(resultados_promotores$delta_m_promoter)), all(is.finite(resultados_promotores$pvalue_methylation)))

# resumir los resultados de los modelos
resumen_promotores_de <- resultados_promotores |> dplyr::group_by(model) |> dplyr::summarise(tested_genes = dplyr::n(), fdr05 = sum(padj_methylation < umbral_fdr, na.rm = TRUE), fdr10 = sum(padj_methylation < umbral_fdr_exp, na.rm = TRUE), higher_methylation = sum(padj_methylation < umbral_fdr & delta_m_promoter > 0, na.rm = TRUE), lower_methylation = sum(padj_methylation < umbral_fdr & delta_m_promoter < 0, na.rm = TRUE), min_fdr = min(padj_methylation, na.rm = TRUE), .groups = "drop")
print(resumen_promotores_de, n = Inf, width = Inf)
guardar_tabla(resultados_promotores, "11_differential_promoter_methylation_n29.csv")
guardar_tabla(resumen_promotores_de, "12_promoter_methylation_model_summary_n29.csv")
saveRDS(modelos_promotores, file.path(outdir, "limma_promoter_models_n29.rds"))

# identificar los candidatos derivados de la metilacion
genes_dmp <- resultados_promotores |> dplyr::filter(model == "Primary model", padj_methylation < umbral_fdr) |> dplyr::pull(gene_symbol)
print(genes_dmp)

# exportar la tabla principal
tabla_promotores_de <- resumen_promotores_de |> dplyr::transmute(Model = model, `Tested genes` = tested_genes, `FDR < 0.05` = fdr05, `FDR < 0.10` = fdr10, Higher = higher_methylation, Lower = lower_methylation, `Minimum FDR` = signif(min_fdr, 3))
guardar_tabla_jpg(tabla_promotores_de, "04_promoter_methylation_model_summary_n29", 14)

# 6. integrar los resultados de metilacion y expresion genica
# combinar los efectos estimados por limma y deseq2
integracion <- resultados_promotores |> dplyr::inner_join(resultados_rna_validos, by = c("gene_symbol", "model"), relationship = "one-to-one") |> dplyr::filter(is.finite(delta_m_promoter), is.finite(log2fc_rna)) |> dplyr::mutate(quadrant = dplyr::case_when(delta_m_promoter > 0 & log2fc_rna < 0 ~ "Higher methylation / Lower expression", delta_m_promoter < 0 & log2fc_rna > 0 ~ "Lower methylation / Higher expression", delta_m_promoter > 0 & log2fc_rna > 0 ~ "Higher methylation / Higher expression", delta_m_promoter < 0 & log2fc_rna < 0 ~ "Lower methylation / Lower expression", TRUE ~ "Zero effect"), inverse_direction = delta_m_promoter * log2fc_rna < 0, significant_rna = !is.na(padj_rna) & padj_rna < umbral_fdr, significant_methylation = !is.na(padj_methylation) & padj_methylation < umbral_fdr, significant_both = significant_rna & significant_methylation)
stopifnot(nrow(integracion) > 0, !anyDuplicated(integracion[, c("model", "gene_symbol")]), setequal(unique(integracion$model), names(formulas_modelos)))

# resumir la cobertura de la integracion sin sobrescribir las variables originales
resumen_integracion <- integracion |> dplyr::group_by(model) |> dplyr::summarise(matched_genes = dplyr::n(), n_significant_rna = sum(significant_rna), n_significant_methylation = sum(significant_methylation), n_significant_both = sum(significant_both), n_inverse_direction = sum(inverse_direction), inverse_direction_pct = 100 * mean(inverse_direction), inverse_rna_deg = sum(inverse_direction & significant_rna), inverse_significant_both = sum(inverse_direction & significant_both), spearman_effect_correlation = stats::cor(log2fc_rna, delta_m_promoter, method = "spearman"), .groups = "drop") |> dplyr::rename(significant_rna = n_significant_rna, significant_methylation = n_significant_methylation, significant_both = n_significant_both, inverse_direction = n_inverse_direction)
stopifnot(all(resumen_integracion$inverse_direction_pct >= 0 & resumen_integracion$inverse_direction_pct <= 100), all(resumen_integracion$inverse_rna_deg <= resumen_integracion$significant_rna), all(resumen_integracion$significant_both <= resumen_integracion$significant_rna), all(resumen_integracion$significant_both <= resumen_integracion$significant_methylation))
print(resumen_integracion, n = Inf, width = Inf)
guardar_tabla(integracion, "13_integrated_methylation_expression_n29.csv")
guardar_tabla(resumen_integracion, "14_multiomics_integration_summary_n29.csv")

# resumir los resultados por cuadrante
resumen_cuadrantes <- integracion |> dplyr::group_by(model, quadrant) |> dplyr::summarise(n_genes = dplyr::n(), rna_deg = sum(significant_rna), methylation_significant = sum(significant_methylation), significant_both = sum(significant_both), .groups = "drop")
print(resumen_cuadrantes, n = Inf, width = Inf)
guardar_tabla(resumen_cuadrantes, "15_quadrant_gene_counts_n29.csv")

# identificar los genes con efectos inversos
candidatos_inversos <- integracion |> dplyr::filter(inverse_direction, significant_rna) |> dplyr::arrange(model, padj_methylation, padj_rna)
candidatos_significativos <- integracion |> dplyr::filter(inverse_direction, significant_both)
guardar_tabla(candidatos_inversos, "16_inverse_direction_rnaseq_candidates_n29.csv")
guardar_tabla(candidatos_significativos, "17_inverse_direction_significant_both_n29.csv")

# crear los quadrant plots
crear_quadrant <- function(datos, nombre) {etiquetas <- dplyr::bind_rows(datos |> dplyr::filter(gene_symbol %in% c(genes_interes, genes_dmp)), datos |> dplyr::filter(significant_both) |> dplyr::arrange(padj_methylation, padj_rna) |> dplyr::slice_head(n = 15)) |> dplyr::distinct(gene_symbol, .keep_all = TRUE)
  ggplot(datos, aes(log2fc_rna, delta_m_promoter)) + geom_point(color = "grey75", alpha = 0.4, size = 0.9) + geom_point(data = datos |> dplyr::filter(significant_rna), aes(color = quadrant), alpha = 0.8, size = 1.6) + geom_point(data = datos |> dplyr::filter(significant_methylation & !significant_rna), shape = 21, fill = "white", color = "black", size = 3, stroke = 1) + geom_point(data = datos |> dplyr::filter(significant_both), shape = 21, fill = "gold", color = "black", size = 2.8) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") + geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") + ggrepel::geom_text_repel(data = etiquetas, aes(label = gene_symbol), size = 3.5, max.overlaps = Inf, seed = 123) + scale_color_manual(values = colores_cuadrantes, breaks = names(colores_cuadrantes), labels = function(x) paste0(x, " (n = ", vapply(x, function(q) sum(datos$significant_rna & datos$quadrant == q, na.rm = TRUE), integer(1)), ")"), drop = FALSE) + labs(title = "Promoter methylation and gene expression in asthma", subtitle = sprintf("%s | %s matched genes | %s RNA-seq DEGs | n = 29", nombre, scales::comma(nrow(datos)), scales::comma(sum(datos$significant_rna, na.rm = TRUE))), x = "RNA-seq log2 fold change (Asthma vs Control)", y = "Adjusted promoter M-value difference", color = "RNA-seq DEG quadrant", caption = "Grey: RNA-seq FDR >= 0.05 or unavailable. Colored: RNA-seq FDR < 0.05.\nOpen circle: methylation FDR < 0.05 only. Gold: FDR < 0.05 in both modalities.\nOpposite directions do not establish causal regulation.") + theme_classic(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical") + guides(color = guide_legend(ncol = 2))}

# generar una figura para cada modelo estadistico
purrr::walk(names(formulas_modelos), function(nombre) {datos <- integracion |> dplyr::filter(model == nombre)
  p <- crear_quadrant(datos, nombre)
  print(p)
  guardar_figura(p, paste0("05_quadrant_", stringr::str_replace_all(tolower(nombre), "[^a-z0-9]+", "_"), "_n29"), 13, 8)})

# comparar exclusivamente los genes diferencialmente expresados
integracion_deg <- integracion |> dplyr::filter(significant_rna)
if (nrow(integracion_deg) > 0) {p_deg <- ggplot(integracion_deg, aes(log2fc_rna, delta_m_promoter, color = quadrant)) + geom_point(alpha = 0.75, size = 1.8) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") + geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") + ggrepel::geom_text_repel(data = integracion_deg |> dplyr::filter(gene_symbol %in% genes_interes), aes(label = gene_symbol), size = 3, max.overlaps = Inf, seed = 123) + facet_wrap(~factor(model, levels = names(formulas_modelos)), labeller = ggplot2::labeller(.default = function(x) paste0(x, " (", vapply(x, function(m) sum(integracion_deg$model == m), integer(1)), " DEGs)"))) + scale_color_manual(values = colores_cuadrantes) + labs(title = "Promoter methylation among differentially expressed genes", subtitle = "RNA-seq FDR < 0.05 | Genes with promoter methylation coverage | n = 29", x = "RNA-seq log2 fold change", y = "Adjusted promoter M-value difference", color = "Quadrant", caption = "RNA-seq significance does not imply significant promoter methylation.") + theme_classic(base_size = 12) + theme(legend.position = "bottom") + guides(color = guide_legend(ncol = 2))
  print(p_deg)
  guardar_figura(p_deg, "06_quadrant_rnaseq_deg_all_models_n29", 15, 7)}

# exportar las tablas principales de la integracion
tabla_integracion <- resumen_integracion |> dplyr::transmute(Model = model, `Matched genes` = matched_genes, `RNA DEGs` = significant_rna, `Methylation FDR < 0.05` = significant_methylation, `Significant in both` = significant_both, `Inverse RNA DEGs` = inverse_rna_deg, `Spearman rho` = round(spearman_effect_correlation, 3))
guardar_tabla_jpg(tabla_integracion, "07_multiomics_integration_summary_n29", 17)
guardar_tabla_jpg(resumen_cuadrantes |> dplyr::rename(Model = model, Quadrant = quadrant, Genes = n_genes, `RNA DEGs` = rna_deg, `Methylation significant` = methylation_significant, `Significant in both` = significant_both), "08_quadrant_gene_counts_n29", 19)

# 7. evaluar la sensibilidad respecto a la cobertura de promotores
# comparar los resultados con diferentes requisitos de cobertura
sensibilidad_cobertura <- purrr::map_dfr(c(1, 2, 3), function(min_cpg) integracion |> dplyr::filter(n_promoter_cpg >= min_cpg) |> dplyr::group_by(model) |> dplyr::summarise(min_promoter_cpg = min_cpg, n_genes = dplyr::n(), inverse_direction_pct = 100 * mean(inverse_direction), inverse_rna_deg = sum(inverse_direction & significant_rna), spearman_effect_correlation = if (dplyr::n() > 2) stats::cor(log2fc_rna, delta_m_promoter, method = "spearman") else NA_real_, .groups = "drop"))
print(sensibilidad_cobertura, n = Inf, width = Inf)
guardar_tabla(sensibilidad_cobertura, "18_promoter_coverage_sensitivity_n29.csv")

# comprobar la concordancia con el resumen principal
control_resumen <- resumen_integracion |> dplyr::select(model, matched_genes, inverse_direction_pct, inverse_rna_deg) |> dplyr::inner_join(sensibilidad_cobertura |> dplyr::filter(min_promoter_cpg == 1), by = "model", suffix = c("_main", "_sensitivity"))
stopifnot(nrow(control_resumen) == length(formulas_modelos), all(control_resumen$matched_genes == control_resumen$n_genes), all(control_resumen$inverse_rna_deg_main == control_resumen$inverse_rna_deg_sensitivity), isTRUE(all.equal(control_resumen$inverse_direction_pct_main, control_resumen$inverse_direction_pct_sensitivity)))

# visualizar la estabilidad de los efectos integrados
p_sensibilidad <- ggplot(sensibilidad_cobertura, aes(factor(min_promoter_cpg), spearman_effect_correlation, group = model, color = model)) + geom_line(linewidth = 0.8) + geom_point(size = 3) + geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") + scale_color_manual(values = colores_modelos) + labs(title = "Sensitivity to promoter CpG coverage", subtitle = "Correlation between methylation and expression effect estimates", x = "Minimum available promoter CpGs per gene", y = "Spearman rho", color = "Statistical model", caption = "Descriptive comparison of existing effect estimates; models were not refitted.") + theme_classic(base_size = 12)
print(p_sensibilidad)
guardar_figura(p_sensibilidad, "09_promoter_coverage_sensitivity_n29", 10, 6)

# exportar la tabla de sensibilidad
tabla_sensibilidad <- sensibilidad_cobertura |> dplyr::transmute(Model = model, `Minimum CpGs` = min_promoter_cpg, Genes = n_genes, `Inverse effects (%)` = round(inverse_direction_pct, 2), `Inverse RNA DEGs` = inverse_rna_deg, `Spearman rho` = round(spearman_effect_correlation, 3))
guardar_tabla_jpg(tabla_sensibilidad, "10_promoter_coverage_sensitivity_n29", 14)

# 8. realizar la anotacion funcional de los candidatos inversos
# definir el universo de genes elegibles
universo_genes <- integracion |> dplyr::filter(model == "Primary model", !is.na(padj_rna)) |> dplyr::pull(gene_symbol) |> unique()
simbolos_validos <- intersect(universo_genes, AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL"))
stopifnot(length(simbolos_validos) > 0)

# recuperar las anotaciones de gene ontology
anotacion_go <- AnnotationDbi::select(org.Hs.eg.db, keys = simbolos_validos, columns = c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL") |> tibble::as_tibble() |> dplyr::filter(!is.na(GOALL), ONTOLOGYALL == "BP") |> dplyr::transmute(gene_symbol = SYMBOL, go_id = GOALL) |> dplyr::distinct()
guardar_tabla(anotacion_go, "19_multiomics_go_annotation_n29.csv")

# definir el universo y los conjuntos funcionales
universo_go <- unique(anotacion_go$gene_symbol)
genes_por_go <- split(anotacion_go$gene_symbol, anotacion_go$go_id)
genes_por_go <- genes_por_go[lengths(genes_por_go) >= 10 & lengths(genes_por_go) <= 500]

# seleccionar los candidatos segun la direccion de los efectos
grupos_inversos <- list("Higher methylation / Lower expression" = candidatos_inversos |> dplyr::filter(model == "Primary model", quadrant == "Higher methylation / Lower expression") |> dplyr::pull(gene_symbol), "Lower methylation / Higher expression" = candidatos_inversos |> dplyr::filter(model == "Primary model", quadrant == "Lower methylation / Higher expression") |> dplyr::pull(gene_symbol))
resumen_go <- purrr::imap_dfr(grupos_inversos, function(genes, nombre) tibble(quadrant = nombre, candidate_genes = length(unique(genes)), annotated_candidates = length(intersect(genes, universo_go)), background_genes = length(universo_go), eligible_go_terms = length(genes_por_go)))
print(resumen_go, width = Inf)
guardar_tabla(resumen_go, "20_functional_annotation_coverage_n29.csv")

# realizar el analisis de sobrerrepresentacion
analizar_go <- function(genes, nombre) {genes <- intersect(unique(genes), universo_go)
  N <- length(universo_go)
  n <- length(genes)
  if (n == 0 || N == 0 || length(genes_por_go) == 0) return(tibble(go_id = character(), quadrant = character(), background_size = integer(), candidate_size = integer(), pathway_size = integer(), overlap = integer(), fold_enrichment = numeric(), pvalue = numeric(), overlapping_genes = character()))
  purrr::imap_dfr(genes_por_go, function(gen_set, go_id) {k <- length(intersect(genes, gen_set))
    K <- length(gen_set)
    tibble(go_id = go_id, quadrant = nombre, background_size = N, candidate_size = n, pathway_size = K, overlap = k, fold_enrichment = (k / n) / (K / N), pvalue = stats::phyper(k - 1, K, N - K, n, lower.tail = FALSE), overlapping_genes = paste(intersect(genes, gen_set), collapse = ";"))})}

resultados_go <- purrr::imap_dfr(grupos_inversos, analizar_go)

# corregir por todas las pruebas funcionales realizadas
resultados_go <- resultados_go |> dplyr::mutate(padj = stats::p.adjust(pvalue, method = "BH")) |> dplyr::arrange(padj)
ids_go_validos <- intersect(unique(resultados_go$go_id), AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"))

if (length(ids_go_validos) > 0) {
  terminos_go <- AnnotationDbi::select(GO.db::GO.db, keys = ids_go_validos, columns = "TERM", keytype = "GOID") |> tibble::as_tibble() |> dplyr::distinct(GOID, .keep_all = TRUE) |> dplyr::rename(go_id = GOID, pathway = TERM)
  resultados_go <- resultados_go |> dplyr::left_join(terminos_go, by = "go_id") |> dplyr::mutate(pathway = dplyr::coalesce(pathway, go_id))} else {resultados_go <- resultados_go |> dplyr::mutate(pathway = go_id)}

go_significativos <- resultados_go |> dplyr::filter(padj < umbral_fdr)
guardar_tabla(resultados_go, "21_inverse_candidates_go_enrichment_n29.csv")
guardar_tabla(go_significativos, "22_significant_go_terms_n29.csv")
print(go_significativos |> dplyr::select(quadrant, pathway, overlap, fold_enrichment, padj), n = Inf)

# visualizar los procesos biologicos significativos
if (nrow(go_significativos) > 0) {go_plot <- go_significativos |> dplyr::group_by(quadrant) |> dplyr::slice_min(padj, n = 10, with_ties = FALSE) |> dplyr::ungroup() |> dplyr::mutate(pathway = stringr::str_wrap(pathway, width = 45))
  p_go <- ggplot(go_plot, aes(fold_enrichment, forcats::fct_reorder(pathway, fold_enrichment), size = overlap, color = -log10(pmax(padj, .Machine$double.xmin)))) + geom_point() + facet_wrap(~quadrant, scales = "free_y") + scale_color_gradient(low = "#C76C59", high = "#315C96") + labs(title = "Functional enrichment of inverse methylation-expression candidates", subtitle = "Primary model | GO Biological Process | Exploratory integration", x = "Fold enrichment", y = NULL, size = "Overlapping genes", color = "-log10(FDR)") + theme_classic(base_size = 11)
  print(p_go)
  guardar_figura(p_go, "11_inverse_candidates_go_enrichment_n29", 16, 9)
  tabla_go <- go_plot |> dplyr::transmute(Quadrant = stringr::str_wrap(quadrant, 25), Pathway = pathway, Genes = overlap, `Fold enrichment` = round(fold_enrichment, 2), FDR = signif(padj, 3))
  guardar_tabla_jpg(tabla_go, "12_significant_go_enrichment_summary_n29", 18, alto = max(5, 0.8 * nrow(tabla_go) + 1.5))}

# documentar el numero de procesos significativos
resumen_enrichment <- tibble(tested_go_hypotheses = nrow(resultados_go), significant_go_hypotheses = nrow(go_significativos))
print(resumen_enrichment)

# 9. analizar la metilacion de los genes candidatos derivados del rnaseq
# verificar la significancia de los candidatos en los tres modelos
evidencia_candidatos_rna <- resultados_rna |> dplyr::filter(gene_symbol %in% genes_interes) |> dplyr::arrange(gene_symbol, model)
print(evidencia_candidatos_rna, n = Inf, width = Inf)
guardar_tabla(evidencia_candidatos_rna, "44_rnaseq_candidate_selection_evidence_n29.csv")

# comprobar la cobertura de los genes seleccionados
cobertura_candidatos <- tibble(gene_symbol = genes_interes) |> dplyr::left_join(cobertura_promotores, by = "gene_symbol") |> dplyr::mutate(n_promoter_cpg = tidyr::replace_na(n_promoter_cpg, 0L), promoter_methylation_available = gene_symbol %in% rownames(beta_promotores), integrated_in_primary = gene_symbol %in% integracion$gene_symbol[integracion$model == "Primary model"])
print(cobertura_candidatos, n = Inf, width = Inf)
guardar_tabla(cobertura_candidatos, "23_candidate_gene_promoter_coverage_n29.csv")
guardar_tabla_jpg(cobertura_candidatos |> dplyr::rename(Gene = gene_symbol, `Promoter CpGs` = n_promoter_cpg, `Methylation available` = promoter_methylation_available, `Integrated gene` = integrated_in_primary), "13_candidate_gene_promoter_coverage_n29", 14)

# identificar los genes disponibles y no disponibles
genes_disponibles <- intersect(genes_interes, rownames(beta_promotores))
genes_sin_cobertura <- setdiff(genes_interes, genes_disponibles)
print(genes_disponibles)
print(genes_sin_cobertura)

# documentar la decision de continuar o no con cada gen
estado_candidatos <- cobertura_candidatos |> dplyr::mutate(selection_source = "Significant RNA-seq genes across three models", analysis_status = dplyr::case_when(n_promoter_cpg == 0 ~ "Not evaluated: no retained promoter CpGs", !promoter_methylation_available ~ "Not evaluated: invalid promoter variance", TRUE ~ "Eligible for promoter methylation analysis"))
print(estado_candidatos, n = Inf, width = Inf)
guardar_tabla(estado_candidatos, "45_rnaseq_candidate_analysis_status_n29.csv")

# comprobar la cobertura en otras regiones genicas
cobertura_regiones_candidatos <- anotacion_regiones |> dplyr::filter(gene_symbol %in% genes_interes) |> dplyr::distinct(cpg_id, gene_symbol, gene_region) |> dplyr::count(gene_symbol, gene_region, name = "n_cpg")
print(cobertura_regiones_candidatos, n = Inf)
guardar_tabla(cobertura_regiones_candidatos, "39_candidate_gene_all_regions_coverage_n29.csv")

# recuperar los resultados estadisticos integrados
resultados_candidatos <- integracion |> dplyr::filter(gene_symbol %in% genes_interes) |> dplyr::select(model, gene_symbol, n_promoter_cpg, log2fc_rna, padj_rna, delta_m_promoter, delta_beta, padj_methylation, quadrant, significant_both)
print(resultados_candidatos, n = Inf, width = Inf)
guardar_tabla(resultados_candidatos, "24_candidate_gene_multiomics_results_n29.csv")

# visualizar la metilacion promedio de los promotores si existe cobertura
if (length(genes_disponibles) > 0) {
  # preparar los beta-values por participante
  datos_candidatos <- beta_promotores[genes_disponibles, , drop = FALSE] |> as.data.frame() |> tibble::rownames_to_column("gene_symbol") |> tidyr::pivot_longer(-gene_symbol, names_to = "geo_id", values_to = "beta") |> dplyr::left_join(manifest |> dplyr::select(geo_id, rnaseq_group, recruitment_source), by = "geo_id") |> dplyr::left_join(cobertura_promotores, by = "gene_symbol") |> dplyr::mutate(gene_label = paste0(gene_symbol, "\n", n_promoter_cpg, " promoter CpG(s)"))
  stopifnot(!anyNA(datos_candidatos$rnaseq_group), !anyDuplicated(datos_candidatos[, c("gene_symbol", "geo_id")]))
  guardar_tabla(datos_candidatos, "25_candidate_gene_promoter_beta_values_n29.csv")
  
  # generar los boxplots por grupo clinico
  p_candidatos <- ggplot(datos_candidatos, aes(rnaseq_group, beta, fill = rnaseq_group)) + geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA) + geom_point(aes(color = rnaseq_group), position = position_jitter(width = 0.12, height = 0, seed = 123), size = 2.2, alpha = 0.8) + facet_wrap(~gene_label) + scale_fill_manual(values = colores) + scale_color_manual(values = colores) + coord_cartesian(ylim = c(0, 1)) + labs(title = "Promoter methylation of persistent asthma-associated genes", subtitle = "RNA-seq candidates | Control n = 15 | Asthma n = 14", x = NULL, y = "Mean promoter beta value", caption = "Each point represents one participant. Boxplots show unadjusted distributions.") + theme_classic(base_size = 12) + theme(legend.position = "none")
  print(p_candidatos)
  guardar_figura(p_candidatos, "14_candidate_gene_promoter_boxplots_n29", 12, 6)
  
  # visualizar los patrones por cohorte de reclutamiento
  p_candidatos_cohorte <- ggplot(datos_candidatos, aes(rnaseq_group, beta, fill = rnaseq_group)) + geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA) + geom_point(aes(color = rnaseq_group), position = position_jitter(width = 0.12, height = 0, seed = 123), size = 2, alpha = 0.8) + facet_grid(gene_label ~ recruitment_source) + scale_fill_manual(values = colores) + scale_color_manual(values = colores) + coord_cartesian(ylim = c(0, 1)) + labs(title = "Candidate gene promoter methylation by recruitment cohort", x = NULL, y = "Mean promoter beta value") + theme_classic(base_size = 12) + theme(legend.position = "none")
  print(p_candidatos_cohorte)
  guardar_figura(p_candidatos_cohorte, "15_candidate_gene_promoter_boxplots_by_cohort_n29", 11, max(6, 3 * length(genes_disponibles)))}

# exportar la tabla de los genes candidatos
if (nrow(resultados_candidatos) > 0) {tabla_candidatos <- resultados_candidatos |> dplyr::transmute(Model = model, Gene = gene_symbol, `Promoter CpGs` = n_promoter_cpg, `RNA log2FC` = round(log2fc_rna, 3), `RNA FDR` = signif(padj_rna, 3), `Promoter delta M` = round(delta_m_promoter, 3), `Delta beta (pp)` = round(delta_beta * 100, 2), `Methylation FDR` = signif(padj_methylation, 3))
  guardar_tabla_jpg(tabla_candidatos, "16_candidate_gene_multiomics_summary_n29", 17)}

# identificar los promotores significativamente metilados
resultados_promotores |> dplyr::filter(model == "Primary model", padj_methylation < umbral_fdr) |> dplyr::select(gene_symbol, n_promoter_cpg, delta_m_promoter, delta_beta, pvalue_methylation, padj_methylation) |> print(n = Inf, width = Inf)

# documentar otros genes diferencialmente expresados con cobertura suficiente
candidatos_rna_con_cobertura <- integracion |> dplyr::filter(model == "Primary model", significant_rna, n_promoter_cpg >= 2) |> dplyr::arrange(padj_rna) |> dplyr::select(gene_symbol, n_promoter_cpg, log2fc_rna, padj_rna, delta_m_promoter, padj_methylation, quadrant)
print(head(candidatos_rna_con_cobertura, 20), n = Inf, width = Inf)
guardar_tabla(candidatos_rna_con_cobertura, "46_rnaseq_deg_with_promoter_coverage_n29.csv")

# 10. explorar las sondas individuales de los candidatos derivados del rnaseq
# cargar los resultados originales de metilacion diferencial
resultados_cpg <- readRDS(file.path(dmdir, "limma_results_all_models_n29.rds"))
resultados_cpg <- purrr::imap_dfr(resultados_cpg, function(datos, nombre) tibble::as_tibble(datos) |> dplyr::mutate(model = nombre))
columnas_cpg <- c("model", "cpg_id", "delta_m", "delta_beta", "pvalue", "padj")
stopifnot(all(columnas_cpg %in% names(resultados_cpg)))

# seleccionar las sondas disponibles
mapeo_candidatos <- mapeo_promotores |> dplyr::filter(gene_symbol %in% genes_interes)

if (nrow(mapeo_candidatos) > 0) {
  # recuperar los beta-values de las sondas individuales
  ids_candidatos <- unique(mapeo_candidatos$cpg_id)
  datos_cpg_candidatos <- matriz_beta[ids_candidatos, , drop = FALSE] |> as.data.frame() |> tibble::rownames_to_column("cpg_id") |> tidyr::pivot_longer(-cpg_id, names_to = "geo_id", values_to = "beta") |> dplyr::inner_join(mapeo_candidatos, by = "cpg_id", relationship = "many-to-many") |> dplyr::left_join(manifest |> dplyr::select(geo_id, rnaseq_group), by = "geo_id")
  guardar_tabla(datos_cpg_candidatos, "26_candidate_gene_individual_cpg_beta_values_n29.csv")
  
  # recuperar los resultados estadisticos de las sondas
  resultados_cpg_candidatos <- resultados_cpg |> dplyr::select(dplyr::all_of(columnas_cpg)) |> dplyr::inner_join(mapeo_candidatos, by = "cpg_id", relationship = "many-to-many") |> dplyr::select(model, gene_symbol, cpg_id, delta_m, delta_beta, pvalue, padj)
  guardar_tabla(resultados_cpg_candidatos, "27_candidate_gene_individual_cpg_results_n29.csv")
  
  # visualizar las sondas de cada gen
  purrr::walk(unique(mapeo_candidatos$gene_symbol), function(gen) {datos <- datos_cpg_candidatos |> dplyr::filter(gene_symbol == gen)
    p <- ggplot(datos, aes(rnaseq_group, beta, fill = rnaseq_group)) + geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA) + geom_point(aes(color = rnaseq_group), position = position_jitter(width = 0.12, height = 0, seed = 123), size = 1.8, alpha = 0.7) + facet_wrap(~cpg_id, ncol = 4) + scale_fill_manual(values = colores) + scale_color_manual(values = colores) + coord_cartesian(ylim = c(0, 1)) + labs(title = paste("Individual promoter CpG methylation:", gen), subtitle = "Filtered promoter CpGs | n = 29", x = NULL, y = "DNA methylation beta value") + theme_classic(base_size = 11) + theme(legend.position = "none")
    print(p)
    guardar_figura(p, paste0("17_individual_promoter_cpg_", gen, "_n29"), 13, max(5, 3 * ceiling(dplyr::n_distinct(datos$cpg_id) / 4)))})}

# 11. evaluar las asociaciones individuales de los candidatos derivados del rnaseq
# identificar los genes presentes en ambas capas moleculares
mapeo_rna_candidatos <- resultados_rna_validos |> dplyr::filter(model == "Primary model", gene_symbol %in% genes_disponibles, gene_id %in% rownames(matriz_vst)) |> dplyr::distinct(gene_symbol, gene_id)
guardar_tabla(mapeo_rna_candidatos, "28_candidate_gene_expression_mapping_n29.csv")
print(mapeo_rna_candidatos, n = Inf)

# inicializar los resultados de asociaciones individuales
correlaciones_genes <- tibble()
asociaciones_genes <- tibble()
stopifnot(identical(colnames(beta_promotores), colnames(matriz_vst)), identical(colnames(matriz_vst), manifest$geo_id))

# definir los modelos de asociacion individual
formulas_asociacion <- list("Unadjusted" = expression_vst ~ promoter_m, "Group and cohort adjusted" = expression_vst ~ promoter_m + rnaseq_group + recruitment_source, "BAL-adjusted" = expression_vst ~ promoter_m + rnaseq_group + recruitment_source + bal_eos_pct)

if (nrow(mapeo_rna_candidatos) > 0) {
  # integrar la metilacion y la expresion de cada participante
  datos_pareados <- purrr::map2_dfr(mapeo_rna_candidatos$gene_symbol, mapeo_rna_candidatos$gene_id, function(gen, id) tibble(gene_symbol = gen, gene_id = id, geo_id = manifest$geo_id, promoter_beta = unname(beta_promotores[gen, ]), promoter_m = unname(m_promotores[gen, ]), expression_vst = unname(matriz_vst[id, ]))) |> dplyr::left_join(manifest |> dplyr::select(geo_id, rnaseq_group, recruitment_source, age, sex, bal_eos_pct), by = "geo_id")
  stopifnot(!anyDuplicated(datos_pareados[, c("gene_symbol", "geo_id")]), !anyNA(datos_pareados), all(is.finite(datos_pareados$expression_vst)))
  guardar_tabla(datos_pareados, "29_paired_candidate_gene_methylation_expression_n29.csv")
  
  # calcular las correlaciones de spearman
  correlaciones_genes <- datos_pareados |> dplyr::group_by(gene_symbol) |> dplyr::group_modify(function(datos, key) {
    if (stats::sd(datos$promoter_beta) == 0 || stats::sd(datos$expression_vst) == 0) return(tibble(n_samples = nrow(datos), spearman_rho = NA_real_, pvalue = NA_real_))
    prueba <- stats::cor.test(datos$promoter_beta, datos$expression_vst, method = "spearman", exact = FALSE)
    tibble(n_samples = nrow(datos), spearman_rho = unname(prueba$estimate), pvalue = prueba$p.value)}) |> dplyr::ungroup() |> dplyr::mutate(padj = stats::p.adjust(pvalue, method = "BH"))
  print(correlaciones_genes, n = Inf, width = Inf)
  guardar_tabla(correlaciones_genes, "30_candidate_gene_spearman_correlations_n29.csv")
  
  # ajustar los modelos de regresion lineal
  asociaciones_genes <- purrr::imap_dfr(formulas_asociacion, function(formula, nombre) datos_pareados |> dplyr::group_by(gene_symbol) |> dplyr::group_modify(function(datos, key) {
    diseno <- model.matrix(formula, data = datos)
    if (qr(diseno)$rank != ncol(diseno) || stats::sd(datos$expression_vst) == 0) return(tibble(n_samples = nrow(datos), estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pvalue = NA_real_, r_squared = NA_real_))
    modelo <- stats::lm(formula, data = datos)
    coeficientes <- summary(modelo)$coefficients
    intervalo <- stats::confint(modelo, "promoter_m")
    tibble(n_samples = stats::nobs(modelo), estimate = coeficientes["promoter_m", "Estimate"], ci_low = intervalo[1, 1], ci_high = intervalo[1, 2], pvalue = coeficientes["promoter_m", "Pr(>|t|)"], r_squared = summary(modelo)$r.squared)}) |> dplyr::ungroup() |> dplyr::mutate(model = nombre)) |> dplyr::group_by(model) |> dplyr::mutate(padj = stats::p.adjust(pvalue, method = "BH")) |> dplyr::ungroup()
  print(asociaciones_genes, n = Inf, width = Inf)
  guardar_tabla(asociaciones_genes, "31_candidate_gene_adjusted_associations_n29.csv")
  
  # visualizar las asociaciones entre participantes
  p_pareados <- ggplot(datos_pareados, aes(promoter_beta, expression_vst)) + geom_smooth(method = "lm", formula = y ~ x, color = "grey40", fill = "grey75", linewidth = 0.7) + geom_point(aes(color = rnaseq_group, shape = recruitment_source), size = 2.8, alpha = 0.85) + facet_wrap(~gene_symbol, scales = "free") + scale_color_manual(values = colores) + labs(title = "Paired promoter methylation and gene expression", subtitle = "Individual-level associations in matched participants", x = "Mean promoter beta value", y = "Variance-stabilized RNA expression", color = "Clinical group", shape = "Recruitment cohort", caption = "Regression lines are unadjusted and descriptive. Adjusted models use promoter M-values.") + theme_classic(base_size = 12)
  print(p_pareados)
  guardar_figura(p_pareados, "18_candidate_gene_paired_associations_n29", 13, 6)
  
  # visualizar los efectos de los modelos de regresion
  asociaciones_validas <- asociaciones_genes |> dplyr::filter(is.finite(estimate), is.finite(ci_low), is.finite(ci_high))
  if (nrow(asociaciones_validas) > 0) {p_asociaciones <- ggplot(asociaciones_validas, aes(estimate, factor(model, levels = rev(names(formulas_asociacion))), color = model)) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") + geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15) + geom_point(size = 3) + facet_wrap(~gene_symbol, scales = "free_x") + labs(title = "Individual methylation-expression associations", subtitle = "Linear regression estimates and 95% confidence intervals", x = "Expression difference per unit promoter M-value", y = NULL, color = "Model", caption = "Confidence intervals are nominal. FDR values are reported separately.") + theme_classic(base_size = 12) + theme(legend.position = "none")
    print(p_asociaciones)
    guardar_figura(p_asociaciones, "19_candidate_gene_association_forest_plot_n29", 13, 6)}
  
  # exportar las correlaciones y asociaciones como tablas jpg
  tabla_correlaciones <- correlaciones_genes |> dplyr::transmute(Gene = gene_symbol, Samples = n_samples, `Spearman rho` = round(spearman_rho, 3), `P-value` = signif(pvalue, 3), FDR = signif(padj, 3))
  tabla_asociaciones <- asociaciones_genes |> dplyr::transmute(Model = model, Gene = gene_symbol, Samples = n_samples, Estimate = round(estimate, 3), `95% CI lower` = round(ci_low, 3), `95% CI upper` = round(ci_high, 3), `P-value` = signif(pvalue, 3), FDR = signif(padj, 3))
  guardar_tabla_jpg(tabla_correlaciones, "20_candidate_gene_spearman_summary_n29", 12)
  guardar_tabla_jpg(tabla_asociaciones, "21_candidate_gene_adjusted_associations_n29", 17)}

# 12. caracterizar synm como candidato exploratorio derivado de la metilacion
# documentar la seleccion post-hoc del candidato --> synm fue identificado despues del analisis diferencial de promotores, pero no pertenece al grupo original de candidatos seleccionados mediante rnaseq
candidatos_metilacion <- resultados_promotores |> dplyr::filter(model == "Primary model", padj_methylation < umbral_fdr) |> dplyr::select(gene_symbol, n_promoter_cpg, delta_m_promoter, delta_beta, pvalue_methylation, padj_methylation) |> dplyr::mutate(selection_source = "Post-hoc selection based on differential promoter methylation")
print(candidatos_metilacion, n = Inf, width = Inf)
guardar_tabla(candidatos_metilacion, "47_methylation_candidate_selection_n29.csv")

# verificar la seleccion de synm antes de continuar
stopifnot("SYNM" %in% candidatos_metilacion$gene_symbol, "SYNM" %in% rownames(beta_promotores), !"SYNM" %in% genes_interes)

# comparar los efectos de metilacion entre los modelos
comparacion_dmp <- resultados_promotores |> dplyr::filter(gene_symbol %in% genes_dmp) |> dplyr::select(gene_symbol, model, n_promoter_cpg, delta_m_promoter, ci_low, ci_high, delta_beta, pvalue_methylation, padj_methylation)
atenuacion_dmp <- comparacion_dmp |> dplyr::group_by(gene_symbol) |> dplyr::mutate(delta_m_primary = delta_m_promoter[model == "Primary model"], attenuation_pct = 100 * (1 - delta_m_promoter / delta_m_primary)) |> dplyr::ungroup()
print(comparacion_dmp, n = Inf, width = Inf)
print(atenuacion_dmp, n = Inf, width = Inf)
guardar_tabla(atenuacion_dmp |> dplyr::filter(gene_symbol == "SYNM"), "42_SYNM_methylation_model_comparison_n29.csv")

# recuperar los resultados transcriptomicos e integrados
resultados_rna_synm <- resultados_rna |> dplyr::filter(gene_symbol == "SYNM")
integracion_synm <- integracion |> dplyr::filter(gene_symbol == "SYNM") |> dplyr::select(model, gene_symbol, n_promoter_cpg, log2fc_rna, padj_rna, delta_m_promoter, delta_beta, padj_methylation, quadrant)
print(resultados_rna_synm, n = Inf, width = Inf)
print(integracion_synm, n = Inf, width = Inf)
guardar_tabla(resultados_rna_synm, "48_SYNM_rnaseq_results_n29.csv")
guardar_tabla(integracion_synm, "49_SYNM_integrated_results_n29.csv")

# recuperar las sondas promotoras y sus resultados originales
sondas_synm <- promotores |> dplyr::filter(gene_symbol == "SYNM")
resultados_cpg_synm <- resultados_cpg |> dplyr::filter(cpg_id %in% sondas_synm$cpg_id) |> dplyr::select(model, cpg_id, delta_m, delta_beta, pvalue, padj)
print(sondas_synm, n = Inf, width = Inf)
print(resultados_cpg_synm, n = Inf, width = Inf)
guardar_tabla(sondas_synm, "50_SYNM_promoter_cpg_annotation_n29.csv")
guardar_tabla(resultados_cpg_synm, "43_SYNM_individual_cpg_results_n29.csv")

# evaluar los niveles absolutos de metilacion
beta_synm <- diferencias_beta |> dplyr::filter(gene_symbol == "SYNM")
print(beta_synm, width = Inf)
guardar_tabla(beta_synm, "51_SYNM_mean_promoter_beta_n29.csv")

# recuperar los datos moleculares pareados
id_synm <- resultados_rna_validos |> dplyr::filter(model == "Primary model", gene_symbol == "SYNM") |> dplyr::pull(gene_id)
stopifnot(length(id_synm) == 1, id_synm %in% rownames(matriz_vst), identical(colnames(matriz_vst), manifest$geo_id), identical(colnames(beta_promotores), manifest$geo_id))
datos_synm <- manifest |> dplyr::mutate(promoter_beta = unname(beta_promotores["SYNM", ]), promoter_m = unname(m_promotores["SYNM", ]), expression_vst = unname(matriz_vst[id_synm, ]))
stopifnot(nrow(datos_synm) == 29, all(is.finite(datos_synm$promoter_beta)), all(is.finite(datos_synm$promoter_m)), all(is.finite(datos_synm$expression_vst)))
guardar_tabla(datos_synm |> dplyr::select(geo_id, rnaseq_group, recruitment_source, bal_eos_pct, promoter_beta, promoter_m, expression_vst), "52_SYNM_paired_molecular_data_n29.csv")

# visualizar la metilacion promedio del promotor
p_synm <- ggplot(datos_synm, aes(rnaseq_group, promoter_beta, fill = rnaseq_group)) + geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA) + geom_point(aes(color = rnaseq_group), position = position_jitter(width = 0.12, height = 0, seed = 123), size = 2.5) + scale_fill_manual(values = colores) + scale_color_manual(values = colores) + scale_y_continuous(labels = scales::label_percent(accuracy = 0.1)) + labs(title = "SYNM promoter methylation in asthma", subtitle = sprintf("Mean methylation across %s promoter CpGs | n = 29", dplyr::n_distinct(sondas_synm$cpg_id)), x = NULL, y = "Mean promoter methylation (%)", caption = "Unadjusted methylation distributions. Post-hoc methylation-derived candidate.") + theme_classic(base_size = 12) + theme(legend.position = "none")
print(p_synm)
guardar_figura(p_synm, "23_SYNM_promoter_methylation_n29", 8, 6)

# visualizar la relacion con los eosinofilos en bal
p_synm_bal <- ggplot(datos_synm, aes(bal_eos_pct, promoter_beta)) + geom_smooth(method = "lm", formula = y ~ x, color = "grey40", fill = "grey80") + geom_point(aes(color = rnaseq_group, shape = recruitment_source), size = 3) + scale_color_manual(values = colores) + scale_y_continuous(labels = scales::label_percent(accuracy = 0.1)) + labs(title = "SYNM promoter methylation and BAL eosinophils", x = "BAL eosinophils (%)", y = "Mean promoter methylation (%)", color = "Clinical group", shape = "Recruitment source", caption = "Regression line is unadjusted and descriptive. Post-hoc analysis.") + theme_classic(base_size = 12)
print(p_synm_bal)
guardar_figura(p_synm_bal, "24_SYNM_methylation_bal_eosinophils_n29", 9, 6)

# evaluar la asociacion de metilacion con los eosinofilos
modelo_synm_base <- stats::lm(promoter_m ~ rnaseq_group + recruitment_source, data = datos_synm)
modelo_synm_bal <- stats::lm(promoter_m ~ rnaseq_group + recruitment_source + bal_eos_pct, data = datos_synm)
print(summary(modelo_synm_bal))
print(stats::confint(modelo_synm_bal))

# exportar los coeficientes del modelo de metilacion
coeficientes_synm_bal <- as.data.frame(summary(modelo_synm_bal)$coefficients) |> tibble::rownames_to_column("predictor") |> tibble::as_tibble() |> dplyr::rename(estimate = Estimate, standard_error = `Std. Error`, statistic = `t value`, pvalue = `Pr(>|t|)`)
intervalos_synm_bal <- as.data.frame(stats::confint(modelo_synm_bal)) |> tibble::rownames_to_column("predictor") |> tibble::as_tibble()
names(intervalos_synm_bal) <- c("predictor", "ci_low", "ci_high")
asociacion_synm_bal <- coeficientes_synm_bal |> dplyr::left_join(intervalos_synm_bal, by = "predictor")
print(asociacion_synm_bal, n = Inf, width = Inf)
guardar_tabla(asociacion_synm_bal, "53_SYNM_adjusted_BAL_association_n29.csv")

# evaluar la contribucion de los eosinofilos al modelo
comparacion_synm_bal <- stats::anova(modelo_synm_base, modelo_synm_bal)
print(comparacion_synm_bal)
guardar_tabla(as.data.frame(comparacion_synm_bal) |> tibble::rownames_to_column("model"), "54_SYNM_nested_model_comparison_n29.csv")

# calcular el incremento de r-cuadrado y el r-cuadrado parcial
r2_base <- summary(modelo_synm_base)$r.squared
r2_bal <- summary(modelo_synm_bal)$r.squared
resumen_r2_synm <- tibble(r2_base = r2_base, r2_bal = r2_bal, delta_r2 = r2_bal - r2_base, partial_r2_bal = (deviance(modelo_synm_base) - deviance(modelo_synm_bal)) / deviance(modelo_synm_base))
print(resumen_r2_synm, width = Inf)
guardar_tabla(resumen_r2_synm, "41_SYNM_bal_variance_explained_n29.csv")

# evaluar la correlacion individual entre metilacion y expresion
cor_synm <- stats::cor.test(datos_synm$promoter_beta, datos_synm$expression_vst, method = "spearman", exact = FALSE)
print(cor_synm)
resumen_cor_synm <- tibble(gene_symbol = "SYNM", n_samples = nrow(datos_synm), spearman_rho = unname(cor_synm$estimate), pvalue = cor_synm$p.value, analysis_type = "Exploratory post-hoc")
guardar_tabla(resumen_cor_synm, "55_SYNM_spearman_correlation_n29.csv")

# evaluar las asociaciones ajustadas entre metilacion y expresion
modelos_synm_expr <- purrr::map(formulas_asociacion, function(formula) stats::lm(formula, data = datos_synm))
stopifnot(all(purrr::map_lgl(modelos_synm_expr, function(modelo) modelo$rank == ncol(model.matrix(modelo)))))

asociaciones_synm_expr <- purrr::imap_dfr(modelos_synm_expr, function(modelo, nombre) {
  coeficientes <- summary(modelo)$coefficients
  intervalo <- stats::confint(modelo, "promoter_m")
  tibble(model = nombre, estimate = coeficientes["promoter_m", "Estimate"], standard_error = coeficientes["promoter_m", "Std. Error"], ci_low = intervalo[1, 1], ci_high = intervalo[1, 2], pvalue = coeficientes["promoter_m", "Pr(>|t|)"], r_squared = summary(modelo)$r.squared)})
print(asociaciones_synm_expr, n = Inf, width = Inf)
guardar_tabla(asociaciones_synm_expr, "40_SYNM_methylation_expression_associations_n29.csv")

# visualizar la asociacion entre metilacion y expresion
p_synm_expr <- ggplot(datos_synm, aes(promoter_beta, expression_vst)) + geom_smooth(method = "lm", formula = y ~ x, color = "grey40", fill = "grey80") + geom_point(aes(color = rnaseq_group, shape = recruitment_source), size = 3) + scale_color_manual(values = colores) + scale_x_continuous(labels = scales::label_percent(accuracy = 0.1)) + labs(title = "SYNM promoter methylation and gene expression", subtitle = sprintf("Spearman rho = %.3f | nominal p = %.3g", unname(cor_synm$estimate), cor_synm$p.value), x = "Mean promoter methylation (%)", y = "Variance-stabilized SYNM expression", color = "Clinical group", shape = "Recruitment source", caption = "Exploratory post-hoc analysis. Regression line is unadjusted.") + theme_classic(base_size = 12)
print(p_synm_expr)
guardar_figura(p_synm_expr, "25_SYNM_methylation_expression_n29", 9, 6)

# comparar la metilacion de las sondas promotoras individuales
datos_cpg_synm <- matriz_beta[unique(sondas_synm$cpg_id), , drop = FALSE] |> as.data.frame() |> tibble::rownames_to_column("cpg_id") |> tidyr::pivot_longer(-cpg_id, names_to = "geo_id", values_to = "beta") |> dplyr::left_join(sondas_synm |> dplyr::distinct(cpg_id, gene_region), by = "cpg_id") |> dplyr::left_join(manifest |> dplyr::select(geo_id, rnaseq_group, recruitment_source, bal_eos_pct), by = "geo_id") |> dplyr::mutate(cpg_label = paste0(cpg_id, "\n", gene_region))
guardar_tabla(datos_cpg_synm, "56_SYNM_individual_cpg_beta_values_n29.csv")

p_cpg_synm <- ggplot(datos_cpg_synm, aes(rnaseq_group, beta, fill = rnaseq_group)) + geom_boxplot(width = 0.55, alpha = 0.35, outlier.shape = NA) + geom_point(aes(color = rnaseq_group), position = position_jitter(width = 0.12, height = 0, seed = 123), size = 2.5) + facet_wrap(~cpg_label) + scale_color_manual(values = colores) + scale_fill_manual(values = colores) + scale_y_continuous(labels = scales::label_percent(accuracy = 0.1)) + labs(title = "Individual SYNM promoter CpG methylation", subtitle = "2 retained promoter CpGs | 15 controls and 14 asthma participants", x = NULL, y = "DNA methylation (%)", caption = "Each panel represents one retained promoter CpG. Distributions are unadjusted.\nNeither CpG was individually significant at FDR < 0.05.") + theme_classic(base_size = 12) + theme(legend.position = "none")
print(p_cpg_synm)
guardar_figura(p_cpg_synm, "26_SYNM_individual_promoter_cpgs_n29", 10, 6)

# visualizar la comparacion de los efectos de metilacion
p_synm_modelos <- atenuacion_dmp |> dplyr::filter(gene_symbol == "SYNM") |> ggplot(aes(delta_m_promoter, factor(model, levels = rev(names(formulas_modelos))), color = model)) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") + geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15) + geom_point(size = 4) + scale_color_manual(values = colores_modelos) + labs(title = "SYNM promoter methylation across statistical models", subtitle = "Adjusted methylation effects and nominal 95% confidence intervals", x = "Adjusted promoter M-value difference", y = NULL, caption = "Attenuation after BAL adjustment does not establish mediation.") + theme_classic(base_size = 12) + theme(legend.position = "none")
print(p_synm_modelos)
guardar_figura(p_synm_modelos, "29_SYNM_methylation_effect_comparison_n29", 10, 5)

# visualizar los coeficientes de las asociaciones con la expresion
p_synm_asociaciones <- ggplot(asociaciones_synm_expr, aes(estimate, factor(model, levels = rev(names(formulas_asociacion))), color = model)) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") + geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15) + geom_point(size = 4) + labs(title = "SYNM methylation-expression associations", subtitle = "Linear regression estimates and nominal 95% confidence intervals", x = "VST expression difference per unit promoter M-value", y = NULL, caption = "Exploratory post-hoc associations; all p-values are nominal.") + theme_classic(base_size = 12) + theme(legend.position = "none")
print(p_synm_asociaciones)
guardar_figura(p_synm_asociaciones, "30_SYNM_expression_association_forest_n29", 10, 5)

# exportar las tablas principales
tabla_synm_modelos <- atenuacion_dmp |> dplyr::filter(gene_symbol == "SYNM") |> dplyr::transmute(Model = model, `Delta M` = round(delta_m_promoter, 3), `95% CI lower` = round(ci_low, 3), `95% CI upper` = round(ci_high, 3), `P-value` = signif(pvalue_methylation, 3), FDR = signif(padj_methylation, 3), `Attenuation (%)` = round(attenuation_pct, 2))
guardar_tabla_jpg(tabla_synm_modelos, "27_SYNM_methylation_model_comparison_n29", 15)

tabla_synm_asociaciones <- asociaciones_synm_expr |> dplyr::transmute(Model = model, Estimate = round(estimate, 3), `Standard error` = round(standard_error, 3), `95% CI lower` = round(ci_low, 3), `95% CI upper` = round(ci_high, 3), `P-value` = signif(pvalue, 3), `Model R-squared` = round(r_squared, 3))
guardar_tabla_jpg(tabla_synm_asociaciones, "28_SYNM_methylation_expression_associations_n29", 16)

tabla_synm_bal <- asociacion_synm_bal |> dplyr::filter(predictor != "(Intercept)") |> dplyr::transmute(Predictor = predictor, Estimate = round(estimate, 4), `95% CI lower` = round(ci_low, 4), `95% CI upper` = round(ci_high, 4), `P-value` = signif(pvalue, 3))
guardar_tabla_jpg(tabla_synm_bal, "31_SYNM_BAL_association_summary_n29", 14)

# guardar los modelos de la caracterizacion exploratoria
saveRDS(list(methylation_base = modelo_synm_base, methylation_BAL = modelo_synm_bal, expression_associations = modelos_synm_expr), file.path(outdir, "SY N M_exploratory_models_n29.rds") |> stringr::str_replace_all("SY N M", "SYNM"))

# resumir los resultados principales de synm
synm_primary <- integracion_synm |> dplyr::filter(model == "Primary model")
synm_bal <- integracion_synm |> dplyr::filter(model == "BAL-adjusted model")
synm_atenuacion <- atenuacion_dmp |> dplyr::filter(gene_symbol == "SYNM", model == "BAL-adjusted model")
synm_bal_coef <- asociacion_synm_bal |> dplyr::filter(predictor == "bal_eos_pct")

resumen_synm <- tibble(metric = c("Promoter CpGs", "Mean methylation in controls (%)", "Mean methylation in asthma (%)", "Unadjusted methylation difference (percentage points)", "Primary adjusted promoter M-value difference", "Primary promoter methylation FDR", "BAL-adjusted promoter M-value difference", "BAL-adjusted promoter methylation FDR", "Effect attenuation after BAL adjustment (%)", "BAL eosinophil regression coefficient", "BAL eosinophil association nominal p-value", "Base model R-squared", "BAL-adjusted model R-squared", "Additional explained variance", "Partial R-squared of BAL eosinophils", "Primary RNA-seq log2 fold change", "Primary RNA-seq FDR", "Methylation-expression Spearman rho", "Methylation-expression correlation nominal p-value"), value = c(dplyr::n_distinct(sondas_synm$cpg_id), beta_synm$mean_beta_control * 100, beta_synm$mean_beta_asthma * 100, beta_synm$delta_beta * 100, synm_primary$delta_m_promoter, synm_primary$padj_methylation, synm_bal$delta_m_promoter, synm_bal$padj_methylation, synm_atenuacion$attenuation_pct, synm_bal_coef$estimate, synm_bal_coef$pvalue, r2_base, r2_bal, resumen_r2_synm$delta_r2, resumen_r2_synm$partial_r2_bal, synm_primary$log2fc_rna, synm_primary$padj_rna, unname(cor_synm$estimate), cor_synm$p.value))
print(resumen_synm, n = Inf, width = Inf)
guardar_tabla(resumen_synm, "57_SYNM_final_summary_n29.csv")
guardar_tabla_jpg(resumen_synm |> dplyr::transmute(Metric = metric, Value = signif(value, 4)), "32_SYNM_final_summary_n29", 15)

# documentar los limites de la interpretacion
# la seleccion de synm y sus asociaciones adicionales son post-hoc
# la asociacion con eosinofilos no demuestra mediacion ni causalidad
# la ausencia de significancia en expresion no demuestra ausencia de efecto
# la cobertura de dos sondas no representa necesariamente todo el promotor
# se requiere validacion en una cohorte independiente
 
# 13. documentar la reproducibilidad y las decisiones metodologicas
# documentar los metodos seleccionados
referencias_metodos <- tibble(method = c("Multi-omics data organization", "Differential promoter methylation", "Differential gene expression", "Variance stabilization", "Paired methylation-expression correlation", "Covariate-adjusted association", "Functional annotation", "Functional overrepresentation analysis"),
  package = c("MultiAssayExperiment", "limma", "DESeq2", "DESeq2", "stats", "stats", "AnnotationDbi / org.Hs.eg.db / GO.db", "stats"),
  function_used = c("MultiAssayExperiment / sampleMap / intersectColumns", "lmFit / eBayes / topTable", "Existing DESeq2 results", "varianceStabilizingTransformation", "cor.test", "lm / confint / anova", "select", "phyper / p.adjust"),
  rationale = c("Preserve participant correspondence across matched molecular datasets", "Estimate adjusted methylation differences with empirical Bayes variance moderation", "Reuse established differential expression models for matched participants", "Obtain continuous expression values for individual-level associations", "Evaluate monotonic associations", "Account for clinical group and recruitment-related covariates", "Identify biological functions associated with selected candidate genes", "Evaluate enrichment using eligible matched and functionally annotated genes"))

guardar_tabla(referencias_metodos, "32_multiomics_method_selection_n29.csv")

# documentar los enfoques alternativos considerados
metodos_alternativos <- tibble(method = c("MOFA2", "MethylMix", "mixOmics / DIABLO", "ELMER"),
  application = c("Unsupervised latent factor analysis", "Methylation-associated expression and methylation states", "Supervised multi-omics classification", "Enhancer-associated regulatory networks"),
  decision = rep("Deferred", 4),
  rationale = c("Additional exploratory objective beyond the current gene-centric integration", "Small cohort and limited coverage for methylation-state modeling", "Predictive modeling requires additional validation and careful control of overfitting", "Enhancer-specific analysis beyond the selected promoter-focused objectives"))

guardar_tabla(metodos_alternativos, "33_alternative_integration_methods_n29.csv")

# documentar los parametros del analisis
parametros <- tibble(parameter = c("Analysis type", "Final paired cohort", "Asthma participants", "Control participants", "Methylation platform", "Filtered CpG input", "Promoter definition", "Promoter aggregation", "Statistical methylation scale", "Beta transformation epsilon", "RNA-seq input", "RNA-seq transformation", "Gene matching", "Statistical models", "Multiple testing correction", "Primary FDR threshold", "Exploratory FDR threshold", "RNA-seq candidate selection", "Methylation candidate selection", "Promoter coverage sensitivity", "Functional annotation universe", "Functional annotation limitations", "Individual-level associations", "SYNM association analysis", "SYNM p-value interpretation", "Interpretation"),
  value = c( "Exploratory gene-centric multi-omics integration",  as.character(nrow(manifest)), as.character(sum(manifest$rnaseq_group == "Asthma")), as.character(sum(manifest$rnaseq_group == "Control")), "GPL13534 / Illumina HumanMethylation450K",
    as.character(nrow(matriz_m)), paste(regiones_promotor, collapse = "; "), "Mean beta-value across unique available promoter CpGs per participant", "Log2 odds transformation of mean promoter beta-value",
    as.character(epsilon), "Existing DESeq2 results from the final matched cohort", "Variance-stabilizing transformation with blind = FALSE", "Unique gene symbols from platform and RNA-seq annotations", "Primary, BAL-adjusted and age/sex-adjusted models", "Benjamini-Hochberg within differential and RNA-seq candidate association models; jointly across GO hypotheses",
    as.character(umbral_fdr), as.character(umbral_fdr_exp), paste(genes_interes, collapse = ", "),
    "SYNM: post-hoc selection based on significant differential promoter methylation in the primary model", "Descriptive comparison requiring at least 1, 2 or 3 available promoter CpGs", "Matched genes with available RNA-seq FDR and GO Biological Process annotation", "Exploratory overrepresentation analysis without explicit adjustment for promoter CpG coverage", "Spearman correlation and covariate-adjusted linear regression", "Promoter methylation versus BAL eosinophils and paired SYNM expression", "Nominal p-values from exploratory post-hoc tests; no independent validation", "Opposite directions and individual-level associations do not establish causal epigenetic regulation"))

guardar_tabla(parametros, "34_multiomics_analysis_parameters_n29.csv")

# documentar las formulas estadisticas
formulas_export <- purrr::imap_dfr(formulas_modelos, function(formula, nombre) tibble(analysis = "Differential promoter methylation", model = nombre, formula = paste(deparse(formula), collapse = " ")))
formulas_asociacion_export <- purrr::imap_dfr(formulas_asociacion, function(formula, nombre) tibble(analysis = "Individual methylation-expression association", model = nombre, formula = paste(deparse(formula), collapse = " ")))
formulas_synm_export <- tibble(analysis = "SYNM post-hoc methylation association", model = c("Base", "BAL-adjusted"), formula = c("promoter_m ~ rnaseq_group + recruitment_source", "promoter_m ~ rnaseq_group + recruitment_source + bal_eos_pct"))
guardar_tabla(dplyr::bind_rows(formulas_export, formulas_asociacion_export, formulas_synm_export), "35_multiomics_model_formulas_n29.csv")

# documentar exclusivamente las versiones de los paquetes utilizados
paquetes <- c("MultiAssayExperiment", "SummarizedExperiment", "S4Vectors", "DESeq2", "limma", "matrixStats", "AnnotationDbi", "org.Hs.eg.db", "GO.db", "tidyverse", "dplyr", "tidyr", "purrr", "readr", "tibble", "stringr", "forcats", "ggplot2", "ggrepel", "gridExtra", "scales", "statmod", "stats")
versiones <- tibble(package = paquetes, version = vapply(paquetes, function(p) as.character(packageVersion(p)), character(1)))
print(versiones, n = Inf)
guardar_tabla(versiones, "36_multiomics_package_versions_n29.csv")
writeLines(c(R.version.string, paste("Platform:", R.version$platform), paste("OS:", R.version$os), "Analysis package versions:", paste(versiones$package, versiones$version, sep = ": ")), file.path(tabdir, "multiomics_session_info_n29.txt"))
writeLines(R.version.string, file.path(tabdir, "multiomics_R_version_n29.txt"))

# exportar las referencias bibliograficas
paquetes_citar <- c("MultiAssayExperiment", "SummarizedExperiment", "limma", "DESeq2", "AnnotationDbi", "org.Hs.eg.db", "GO.db")
referencias <- unlist(lapply(paquetes_citar, function(p) c(paste0("PACKAGE: ", p), capture.output(citation(p)), "")), use.names = FALSE)
referencias <- c(referencias, "R STATISTICAL COMPUTING ENVIRONMENT", capture.output(citation()))
writeLines(referencias, file.path(tabdir, "multiomics_methodological_references.txt"))

# documentar las fuentes principales
fuentes_metodos <- tibble(
  package = c("MultiAssayExperiment", "limma", "DESeq2", "stats", "stats", "stats", "AnnotationDbi", "org.Hs.eg.db", "GO.db"),
  reference = c("Ramos et al. (2017)", "Ritchie et al. (2015)", "Love et al. (2014)", "R documentation: cor.test", "R documentation: lm", "R documentation: phyper", "Bioconductor package documentation", "Bioconductor package documentation", "Bioconductor package documentation"),
  url = c("https://doi.org/10.1158/0008-5472.CAN-17-0344", "https://doi.org/10.1093/nar/gkv007", "https://doi.org/10.1186/s13059-014-0550-8", "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/cor.test.html", "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html", "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Hypergeometric.html", "https://bioconductor.org/packages/AnnotationDbi", "https://bioconductor.org/packages/org.Hs.eg.db", "https://bioconductor.org/packages/GO.db"))

guardar_tabla(fuentes_metodos, "37_multiomics_methodological_sources_n29.csv")

# resumir los resultados principales
resumen_final <- tibble(
  metric = c("Matched participants", "RNA-seq features", "Filtered CpG probes", "Promoter-associated CpGs", "Valid promoter genes", "Matched genes in primary model", "RNA-seq DEGs with promoter methylation", "Significant promoters in primary model", "Genes significant in both modalities", "Inverse-direction RNA-seq DEGs", "Inverse-direction genes significant in both modalities", "RNA-seq-selected candidate genes", "RNA-seq-selected candidates with valid promoter methylation", "RNA-seq-selected candidates without retained promoter CpGs", "RNA-seq-selected candidates with paired association analysis", "Significant GO hypotheses", "Post-hoc methylation candidates with paired association analysis"),
  value = c(nrow(manifest), nrow(matriz_vst), nrow(matriz_m), dplyr::n_distinct(promotores$cpg_id), nrow(beta_promotores), sum(integracion$model == "Primary model"), sum(integracion$model == "Primary model" & integracion$significant_rna), sum(resultados_promotores$model == "Primary model" & resultados_promotores$padj_methylation < umbral_fdr, na.rm = TRUE), sum(integracion$model == "Primary model" & integracion$significant_both), sum(integracion$model == "Primary model" & integracion$inverse_direction & integracion$significant_rna), sum(integracion$model == "Primary model" & integracion$inverse_direction & integracion$significant_both), length(genes_interes), length(genes_disponibles), sum(cobertura_candidatos$n_promoter_cpg == 0), nrow(correlaciones_genes), nrow(go_significativos), dplyr::n_distinct(resumen_cor_synm$gene_symbol)))

guardar_tabla(resumen_final, "38_multiomics_final_summary_n29.csv")
guardar_tabla_jpg(resumen_final |> dplyr::rename(Metric = metric, Count = value), "22_multiomics_final_summary_n29", 15)

# documentar las limitaciones y las perspectivas futuras
limitaciones <- tibble(topic = c("Sample size", "Promoter coverage", "RNA-seq-selected candidates", "Differential effect integration", "Functional enrichment", "SYNM candidate selection", "BAL adjustment", "Methylation-expression associations", "Cellular heterogeneity", "Future validation"),
  limitation = c("The matched cohort includes 29 participants, limiting statistical power.", "Promoter methylation represents retained CpGs rather than complete promoter regions.", "Original RNA-seq candidates cannot be evaluated when retained promoter CpGs are unavailable.", "Opposite effect directions and separate FDR values do not constitute a formal joint significance test.", "Overrepresentation analysis does not explicitly adjust for variation in CpG coverage.", "SYNM was selected after observing the differential methylation results.", "Effect attenuation after BAL adjustment does not establish causal mediation.", "Non-significant associations do not establish the absence of transcriptional regulation.", "Bulk molecular profiles may reflect differences in cellular composition.", "Independent cohorts and functional experiments are required to establish biological relevance."))
guardar_tabla(limitaciones, "58_multiomics_limitations_future_work_n29.csv")

# verificar la correspondencia de las matrices y los resultados
stopifnot(methods::validObject(mae), nrow(SummarizedExperiment::colData(mae)) == 29, identical(colnames(matriz_vst), manifest$geo_id), identical(colnames(matriz_m), manifest$geo_id), identical(colnames(beta_promotores), manifest$geo_id), identical(dimnames(beta_promotores), dimnames(m_promotores)), all(is.finite(m_promotores)), all(matrixStats::rowVars(m_promotores) > 0), !anyDuplicated(integracion[, c("model", "gene_symbol")]), all(integracion$gene_symbol %in% rownames(beta_promotores)), all(resultados_promotores$gene_symbol %in% rownames(m_promotores)), all(resumen_integracion$inverse_direction_pct >= 0 & resumen_integracion$inverse_direction_pct <= 100), all(resumen_integracion$inverse_rna_deg <= resumen_integracion$significant_rna), nrow(datos_synm) == nrow(manifest), !"SYNM" %in% genes_interes)

# mostrar los resultados definitivos
print(resumen_final, n = Inf, width = Inf)
print(resumen_promotores_de, n = Inf, width = Inf)
print(resumen_integracion, n = Inf, width = Inf)
print(sensibilidad_cobertura, n = Inf, width = Inf)
print(resumen_enrichment, width = Inf)
print(estado_candidatos, n = Inf, width = Inf)
print(candidatos_metilacion, n = Inf, width = Inf)
print(integracion_synm, n = Inf, width = Inf)
print(atenuacion_dmp, n = Inf, width = Inf)
print(resumen_cor_synm, width = Inf)
print(asociaciones_synm_expr, n = Inf, width = Inf)
print(resumen_r2_synm, width = Inf)
print(resumen_synm, n = Inf, width = Inf)

if (nrow(correlaciones_genes) > 0) print(correlaciones_genes, n = Inf, width = Inf)
if (nrow(asociaciones_genes) > 0) print(asociaciones_genes, n = Inf, width = Inf)

# 14. exportar las tablas adicionales para la presentacion
guardar_tabla_jpg(resumen_rna, "33_rnaseq_gene_mapping_summary_n29", ancho = 14, titulo = "RNA-seq gene mapping for multi-omics integration")
guardar_tabla_jpg(resumen_enrichment, "34_multiomics_go_enrichment_summary_n29", ancho = 12, titulo = "Functional enrichment of inverse-direction candidates", nota = "No GO Biological Process hypotheses passed the FDR threshold in the current analysis.")
tabla_evidencia_rna <- evidencia_candidatos_rna |> dplyr::transmute(Gene = gene_symbol, `Ensembl ID` = gene_id, Model = model, `Log2 fold change` = round(log2fc_rna, 3), `P-value` = signif(pvalue_rna, 3), FDR = signif(padj_rna, 3))
guardar_tabla_jpg(tabla_evidencia_rna, "35_rnaseq_candidate_selection_evidence_n29", ancho = 15, titulo = "Evidence for RNA-seq candidate selection")
guardar_tabla_jpg(integracion_synm, "36_SYNM_integrated_results_n29", ancho = 17, titulo = "Integrated methylation and expression results for SYNM")
tabla_cpg_synm_presentacion <- resultados_cpg_synm |> dplyr::left_join(sondas_synm |> dplyr::distinct(cpg_id, gene_region), by = "cpg_id") |> dplyr::transmute(Model = model, CpG = cpg_id, Region = gene_region, `Delta M` = round(delta_m, 3), `Delta beta (pp)` = round(delta_beta * 100, 3), `P-value` = signif(pvalue, 3), FDR = signif(padj, 3))
guardar_tabla_jpg(tabla_cpg_synm_presentacion, "37_SYNM_individual_cpg_results_n29", ancho = 16, titulo = "Differential methylation of individual SYNM promoter CpGs")
tabla_r2_synm <- tibble(Metric = c("Base model R-squared (%)", "BAL-adjusted model R-squared (%)", "Additional explained variance (percentage points)", "Partial R-squared of BAL eosinophils (%)"), Value = round(100 * c(resumen_r2_synm$r2_base, resumen_r2_synm$r2_bal, resumen_r2_synm$delta_r2, resumen_r2_synm$partial_r2_bal), 2))
guardar_tabla_jpg(tabla_r2_synm, "38_SYNM_bal_variance_explained_n29", ancho = 12, titulo = "Contribution of BAL eosinophils to SYNM methylation variability", nota = "Exploratory post-hoc analysis within the discovery cohort.")
guardar_tabla_jpg(resumen_cor_synm, "39_SYNM_spearman_correlation_n29", ancho = 13, titulo = "Paired SYNM methylation-expression correlation", nota = "Nominal P-value from an exploratory post-hoc analysis.")
guardar_tabla_jpg(beta_synm |> dplyr::transmute(Gene = gene_symbol, `Control methylation (%)` = round(mean_beta_control * 100, 3), `Asthma methylation (%)` = round(mean_beta_asthma * 100, 3), `Difference (percentage points)` = round(delta_beta * 100, 3)), "40_SYNM_mean_promoter_methylation_n29", ancho = 14, titulo = "Absolute SYNM promoter methylation levels")
