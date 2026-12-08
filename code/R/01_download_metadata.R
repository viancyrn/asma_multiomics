# Proyecto: Asma multiomics
# Dataset: GSE201872
# Objetivo= descargar y explorar los metadatos de GEO

# 1. preparar el entorno y cargar los metadatos
library(tidyverse)
library(GEOquery)
library(Biobase)
library(gridExtra)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

datadir <- "data/metadata"
tabdir <- "results/clinical_eda/tables"
figdir <- "results/clinical_eda/figures"
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

# recuperar los metadatos de geo o utilizar la copia local
ruta_geo <- file.path(datadir, "gse201872_metadata.rds")

if (file.exists(ruta_geo)) {
  gse <- readRDS(ruta_geo)
} else {
  gse <- GEOquery::getGEO("GSE201872", GSEMatrix = TRUE, getGPL = FALSE)
  saveRDS(gse, ruta_geo)
}

# identificar y verificar las plataformas
platform_ids <- sub(".*(GPL[0-9]+).*", "\\1", names(gse))

stopifnot(length(gse) == 2, setequal(platform_ids, c("GPL13534", "GPL21145")))

metadata_list <- Map(function(x, platform) {
  datos <- Biobase::pData(x)
  datos$platform <- platform
  datos
}, gse, platform_ids)

print(tibble(platform = platform_ids, n_samples = lengths(lapply(metadata_list, rownames))))

# 2. extraer y validar las variables clinicas
# separar los nombres y valores de las caracteristicas geo
parse_metadata <- function(datos) {
  columnas <- grep("^characteristics_ch1", names(datos), value = TRUE)
  stopifnot(length(columnas) > 0)
  
  nombres <- trimws(sub(":.*$", "", as.character(datos[1, columnas])))
  valores <- lapply(datos[columnas], function(x) trimws(sub("^[^:]*:", "", as.character(x))))
  
  names(valores) <- nombres
  stopifnot(!anyDuplicated(names(valores)))
  
  tibble::as_tibble(valores) |>
    dplyr::mutate(
      geo_accession = datos$geo_accession,
      platform = datos$platform,
      .before = 1
    )
}

clinical_metadata <- dplyr::bind_rows(lapply(metadata_list, parse_metadata))

columnas_requeridas <- c(
  "geo_accession", "geo_id", "platform", "asthma", "age", "bmi",
  "current_smok", "Sex", "batch", "recruitment source"
)

stopifnot(
  all(columnas_requeridas %in% names(clinical_metadata)),
  nrow(clinical_metadata) == 142,
  !anyDuplicated(clinical_metadata$geo_accession),
  !anyDuplicated(clinical_metadata$geo_id)
)

# convertir variables numericas sin perder valores no reconocidos
variables_numericas <- intersect(c(
  "age", "step", "ige", "bmi", "fvc_abs", "fev1_abs",
  "fev1_pct", "feno", "bal_neut", "bal_eo",
  "blood_eo_abs", "ancestry_pc1", "ancestry_pc2", "ancestry_pc3"
), names(clinical_metadata))

conversiones_invalidas <- purrr::map_dfr(variables_numericas, function(variable) {
  original <- trimws(as.character(clinical_metadata[[variable]]))
  original[original %in% c("", "NA", "N/A", "NaN")] <- NA_character_
  convertido <- suppressWarnings(as.numeric(original))
  
  tibble(
    variable = variable,
    n_invalid = sum(is.na(convertido) & !is.na(original))
  )
})

stopifnot(all(conversiones_invalidas$n_invalid == 0))

# convertir variables numericas y reconocer valores faltantes
clinical_metadata <- clinical_metadata |>
  dplyr::mutate(dplyr::across(dplyr::all_of(variables_numericas), ~ {
    valores <- trimws(as.character(.x))
    valores[valores %in% c("", "NA", "N/A", "NaN")] <- NA_character_
    as.numeric(valores)
  }))

# comprobar la distribucion de muestras
print(clinical_metadata |> dplyr::count(platform, asthma))

# 3. aplicar los criterios de elegibilidad
# seleccionar gpl13534, bmi < 30 y participantes no fumadores
eligible_candidates <- clinical_metadata |>
  dplyr::filter(platform == "GPL13534", !is.na(bmi), bmi < 30, current_smok == "No")

stopifnot(
  !anyDuplicated(eligible_candidates$geo_id),
  all(eligible_candidates$platform == "GPL13534"),
  all(eligible_candidates$bmi < 30),
  all(eligible_candidates$current_smok == "No")
)

print(eligible_candidates |> dplyr::count(`recruitment source`, asthma))

# comprobar que la seleccion reproduce los candidatos utilizados en script 2
ruta_candidatos <- file.path(datadir, "eligible_methylation_candidates.rds")

if (!file.exists(ruta_candidatos) && file.exists("results/eligible_methylation_candidates.rds")) {
  ruta_candidatos <- "results/eligible_methylation_candidates.rds"
}

if (file.exists(ruta_candidatos)) {
  candidatos_anteriores <- readRDS(ruta_candidatos)
  stopifnot(setequal(eligible_candidates$geo_id, candidatos_anteriores$geo_id))
}

# 4. resumir disponibilidad y caracteristicas de los candidatos
# tabla 1: disponibilidad por plataforma y elegibilidad
table_1 <- dplyr::bind_rows(
  clinical_metadata |>
    dplyr::count(platform, asthma, name = "n") |>
    dplyr::mutate(Stage = "Before filtering", Platform = platform),
  eligible_candidates |>
    dplyr::count(asthma, name = "n") |>
    dplyr::mutate(Stage = "After filtering", Platform = "GPL13534")
) |>
  dplyr::select(Stage, Platform, asthma, n) |>
  tidyr::complete(tidyr::nesting(Stage, Platform), asthma = c("Asthma", "Control"), fill = list(n = 0)) |>
  tidyr::pivot_wider(names_from = asthma, values_from = n, values_fill = 0) |>
  dplyr::mutate(Total = Asthma + Control) |>
  dplyr::arrange(factor(Stage, levels = c("Before filtering", "After filtering")), Platform)

# tabla 2: distribucion por cohorte de reclutamiento
table_2 <- eligible_candidates |>
  dplyr::filter(`recruitment source` %in% c("ABRIDGE", "CABFIR")) |>
  dplyr::count(`recruitment source`, asthma, name = "n") |>
  tidyr::complete(`recruitment source` = c("ABRIDGE", "CABFIR"),
                  asthma = c("Asthma", "Control"), fill = list(n = 0)) |>
  tidyr::pivot_wider(names_from = asthma, values_from = n, values_fill = 0) |>
  dplyr::mutate(
    Total = Asthma + Control,
    `Asthma, n (%)` = sprintf("%d (%.1f%%)", Asthma, 100 * Asthma / Total),
    `Control, n (%)` = sprintf("%d (%.1f%%)", Control, 100 * Control / Total)
  ) |>
  dplyr::transmute(`Study cohort` = `recruitment source`, `Asthma, n (%)`, `Control, n (%)`, Total)

# tabla 3: caracteristicas de candidatos elegibles de abridge y cabfir
descriptive_data <- eligible_candidates |>
  dplyr::filter(`recruitment source` %in% c("ABRIDGE", "CABFIR"))

fmt_continuo <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return("NA")
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  sprintf("%.1f [%.1f-%.1f]; %.1f-%.1f", q[2], q[1], q[3], min(x), max(x))
}

fmt_categoria <- function(x, valor) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  if (!length(x)) return("NA")
  sprintf("%d (%.1f%%)", sum(x == valor), 100 * mean(x == valor))
}

resumir_grupo <- function(grupo) {
  datos <- descriptive_data |> dplyr::filter(asthma == grupo)
  tibble(
    Characteristic = c("Number of candidates", "Age, median [Q1-Q3]; min-max",
                       "BMI, median [Q1-Q3]; min-max", "Sex: Female, n (%)",
                       "Sex: Male, n (%)", "Current non-smoker, n (%)"),
    Value = c(as.character(nrow(datos)), fmt_continuo(datos$age),
              fmt_continuo(datos$bmi), fmt_categoria(datos$Sex, "Female"),
              fmt_categoria(datos$Sex, "Male"), fmt_categoria(datos$current_smok, "No"))
  ) |>
    dplyr::rename(!!grupo := Value)
}

table_3 <- dplyr::left_join(resumir_grupo("Asthma"), resumir_grupo("Control"), by = "Characteristic")

print(table_1)
print(table_2)
print(table_3, n = Inf)

# 5. guardar los resultados
# reutilizar una funcion para exportar las tres tablas como jpg
# guardar las tablas seleccionadas como imagenes jpg
source("code/R/utils/visualization.R")

guardar_tabla_jpg <- function(datos, nombre, ancho = 12, alto = NULL, titulo = NULL, nota = NULL) {
  nombre <- sub("\\.(csv|png|jpg|jpeg)$", "", nombre, ignore.case = TRUE)
  if (is.null(titulo)) titulo <- tools::toTitleCase(gsub("_", " ", sub("^[0-9]+_", "", sub("_n[0-9]+$", "", nombre))))
  destino <- file.path(figdir, paste0(nombre, ".jpg"))
  exportar_tabla_jpg(datos, destino, titulo, nota = nota, ancho = ancho, alto = alto)
}

# conservar los titulos y las notas originales de las tablas clinicas
guardar_tabla_metadata <- function(datos, archivo, titulo, nota = NULL, alto = NULL) guardar_tabla_jpg(datos, archivo, ancho = 13, alto = alto, titulo = titulo, nota = nota)


readr::write_csv(table_1, file.path(tabdir, "01_sample_availability.csv"))
readr::write_csv(table_2, file.path(tabdir, "02_study_cohort_distribution.csv"))
readr::write_csv(table_3, file.path(tabdir, "03_clinical_characteristics.csv"))

guardar_tabla_metadata(table_1, "01_sample_availability.jpg", "Table 1. DNA methylation sample availability and eligibility")
guardar_tabla_metadata(table_2, "02_study_cohort_distribution.jpg", "Table 2. Eligible candidates by study cohort")
guardar_tabla_metadata(table_3, "03_clinical_characteristics.jpg", "Table 3. Clinical characteristics of eligible candidates")

# conservar los datos para la seleccion multiomica en script 2
saveRDS(eligible_candidates, file.path(datadir, "eligible_methylation_candidates.rds"))

stopifnot(file.exists(file.path(datadir, "eligible_methylation_candidates.rds")))
