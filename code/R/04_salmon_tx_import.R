
# 1. preparar el entorno y las muestras
library(tximport)
library(tibble)

setwd("/Volumes/BACKUPS/asma_multiomics")

outdir <- "results/gene_expression"
quantdir <- "results/pseudoalignment/salmon_quant_final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# reunir las 20 muestras originales y las 11 adicionales
muestras_originales <- trimws(readLines("samples.txt", warn = FALSE))
muestras_extra <- trimws(readLines("samples_extra_n11.txt", warn = FALSE))

muestras_originales <- muestras_originales[nzchar(muestras_originales)]
muestras_extra <- muestras_extra[nzchar(muestras_extra)]
muestras <- c(muestras_originales, muestras_extra)

stopifnot(
  length(muestras_originales) == 20,
  length(muestras_extra) == 11,
  length(muestras) == 31,
  !anyDuplicated(muestras)
)

# localizar los archivos de cuantificacion
archivos <- file.path(quantdir, muestras, "quant.sf")
names(archivos) <- muestras

stopifnot(all(file.exists(archivos)), all(file.info(archivos)$size > 0))

# 2. validar la anotacion de transcritos y genes
archivo_tx2gene <- file.path(outdir, "tx2gene_fasta.rds")
stopifnot(file.exists(archivo_tx2gene))

tx2gene <- readRDS(archivo_tx2gene)

stopifnot(
  all(c("TXNAME", "GENEID") %in% names(tx2gene)),
  !anyNA(tx2gene[, c("TXNAME", "GENEID")]),
  !anyDuplicated(tx2gene$TXNAME)
)

# comprobar la correspondencia de identificadores en todas las muestras
cobertura <- vapply(archivos, function(ruta) {
  ids <- read.delim(ruta, stringsAsFactors = FALSE)$Name
  mean(ids %in% tx2gene$TXNAME) * 100
}, numeric(1))

resumen_cobertura <- tibble(
  sample = names(cobertura),
  transcript_id_match_percent = unname(cobertura)
)

print(summary(resumen_cobertura$transcript_id_match_percent))
stopifnot(all(cobertura == 100))

# 3. importar las cuantificaciones con tximport
# conservar los conteos estimados y las longitudes de transcritos
txi <- tximport::tximport(
  files = archivos,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)

stopifnot(
  ncol(txi$counts) == 31,
  identical(colnames(txi$counts), muestras),
  identical(dim(txi$counts), dim(txi$length)),
  all(is.finite(txi$counts)),
  all(txi$counts >= 0),
  !anyDuplicated(rownames(txi$counts))
)

# 4. resumir los conteos estimados por muestra
resumen_muestras <- tibble(
  sample = colnames(txi$counts),
  estimated_counts = colSums(txi$counts),
  detected_genes = colSums(txi$counts > 0)
)

print(resumen_muestras, n = Inf)

resumen_importacion <- tibble(
  n_samples = ncol(txi$counts),
  n_genes = nrow(txi$counts),
  genes_with_nonzero_counts = sum(rowSums(txi$counts) > 0),
  median_estimated_counts = median(resumen_muestras$estimated_counts)
)

print(resumen_importacion)

# 5. guardar los resultados para deseq2
# verificar que la nueva importacion reproduce los datos existentes
ruta_anterior <- file.path(outdir, "tximport_gene_counts_n31.rds")

if (file.exists(ruta_anterior)) {
  txi_anterior <- readRDS(ruta_anterior)
  
  stopifnot(
    identical(dimnames(txi$counts), dimnames(txi_anterior$counts)),
    isTRUE(all.equal(txi$counts, txi_anterior$counts, tolerance = 1e-8)),
    isTRUE(all.equal(txi$length, txi_anterior$length, tolerance = 1e-8))
  )
}
saveRDS(txi, file.path(outdir, "tximport_gene_counts_n31.rds"))
write.csv(resumen_muestras, file.path(outdir, "01_estimated_counts_n31.csv"), row.names = FALSE)

stopifnot(
  file.exists(file.path(outdir, "tximport_gene_counts_n31.rds")),
  identical(colnames(readRDS(file.path(outdir, "tximport_gene_counts_n31.rds"))$counts), muestras)
)