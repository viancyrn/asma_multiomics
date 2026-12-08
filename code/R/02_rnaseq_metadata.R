# 1. preparar el entorno y cargar los candidatos
library(tidyverse)
library(GEOquery)
library(gridExtra)

# verificar el directorio raiz del proyecto
stopifnot(dir.exists("code/R"), dir.exists("data"), dir.exists("results"))

datadir <- "data/metadata"
tabdir <- "results/clinical_eda/tables"
figdir <- "results/clinical_eda/figures"
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

# localizar los candidatos elegibles del analisis de metilacion
rutas_candidatos <- c(
  "data/metadata/eligible_methylation_candidates.rds",
  "results/eligible_methylation_candidates.rds"
)

rutas_candidatos <- rutas_candidatos[file.exists(rutas_candidatos)]
stopifnot(length(rutas_candidatos) > 0)

eligible_candidates <- readRDS(rutas_candidatos[1])

stopifnot(
  "geo_id" %in% names(eligible_candidates),
  !anyDuplicated(eligible_candidates$geo_id)
)

# 2. vincular los participantes de metilacion y rnaseq
# recuperar los metadatos de geo o utilizar la copia local
ruta_rnaseq <- file.path(datadir, "rnaseq_metadata_gse201955.rds")

if (file.exists(ruta_rnaseq)) {
  rnaseq_metadata <- readRDS(ruta_rnaseq)
} else {
  gse_rnaseq <- GEOquery::getGEO("GSE201955", GSEMatrix = FALSE)
  
  rnaseq_metadata <- purrr::map_dfr(GEOquery::GSMList(gse_rnaseq), function(gsm) {
    meta <- GEOquery::Meta(gsm)
    caracteristicas <- meta$characteristics_ch1
    caracteristicas <- caracteristicas[grepl(":", caracteristicas, fixed = TRUE)]
    claves <- trimws(sub(":.*$", "", caracteristicas))
    valores <- trimws(sub("^[^:]*:", "", caracteristicas))
    names(valores) <- paste0(claves, ":ch1")
    
    tibble::as_tibble(c(
      list(
        title = meta$title[1],
        geo_accession = meta$geo_accession[1],
        description = meta$description[1],
        relation = paste(meta$relation, collapse = " | ")
      ),
      as.list(valores[!duplicated(names(valores))])
    ))
  })
  
  saveRDS(rnaseq_metadata, ruta_rnaseq)
}

stopifnot(
  all(c("geo_accession", "description", "asthma:ch1", "age:ch1",
        "bmi:ch1", "current_smok:ch1", "maternal asthma:ch1") %in% names(rnaseq_metadata)),
  !anyDuplicated(rnaseq_metadata$description)
)

# identificar participantes presentes en ambas plataformas
multiomics_candidates <- eligible_candidates |>
  dplyr::filter(geo_id %in% rnaseq_metadata$description)

stopifnot(nrow(multiomics_candidates) > 0, !anyDuplicated(multiomics_candidates$geo_id))

# verificar concordancia del diagnostico
diagnostico <- multiomics_candidates |>
  dplyr::select(geo_id, asthma) |>
  dplyr::left_join(
    rnaseq_metadata |> dplyr::transmute(geo_id = description, asthma_rnaseq = `asthma:ch1`),
    by = "geo_id"
  )

print(diagnostico |> dplyr::count(asthma, asthma_rnaseq))
stopifnot(all(!is.na(diagnostico$asthma_rnaseq) & diagnostico$asthma == diagnostico$asthma_rnaseq))

# 3. seleccionar y validar la cohorte final
# incluir participantes de abridge y cabfir con bmi < 30 y sin tabaquismo actual
selected_samples <- multiomics_candidates |>
  dplyr::filter(`recruitment source` %in% c("ABRIDGE", "CABFIR"),
                as.numeric(bmi) < 30, current_smok == "No") |>
  dplyr::ungroup()

stopifnot(
  nrow(selected_samples) == 31,
  dplyr::n_distinct(selected_samples$geo_id) == 31,
  sum(selected_samples$asthma == "Asthma") == 15,
  sum(selected_samples$asthma == "Control") == 16
)

print(selected_samples |> dplyr::count(`recruitment source`, asthma))

# comprobar la identidad de los participantes previamente seleccionados
ruta_selected <- file.path(datadir, "selected_samples_n31.rds")

if (file.exists(ruta_selected)) {
  selected_anterior <- readRDS(ruta_selected)
  stopifnot(setequal(selected_samples$geo_id, selected_anterior$geo_id))
} else {
  saveRDS(selected_samples, ruta_selected)
}

# vincular los identificadores geo de ambas omicas
rnaseq_accessions <- rnaseq_metadata |>
  dplyr::transmute(
    geo_id = description,
    rnaseq_gsm = geo_accession,
    maternal_asthma_rnaseq = `maternal asthma:ch1`,
    age_rnaseq = as.numeric(`age:ch1`),
    bmi_rnaseq = as.numeric(`bmi:ch1`),
    smoking_rnaseq = dplyr::recode(`current_smok:ch1`, "N" = "No", "Y" = "Yes", .default = NA_character_)
  )

sample_manifest <- selected_samples |>
  dplyr::transmute(
    geo_id,
    methylation_gsm = geo_accession,
    rnaseq_group = asthma,
    maternal_asthma = `maternal asthma`,
    recruitment_source = `recruitment source`,
    batch,
    age = as.numeric(age),
    sex = Sex,
    bmi = as.numeric(bmi),
    current_smok
  ) |>
  dplyr::left_join(rnaseq_accessions, by = "geo_id")

# comprobar concordancia clinica entre plataformas
clinical_comparison <- sample_manifest |>
  dplyr::summarise(
    participants = dplyr::n(),
    age_matches = sum(age == age_rnaseq, na.rm = TRUE),
    bmi_matches = sum(dplyr::near(bmi, bmi_rnaseq), na.rm = TRUE),
    smoking_matches = sum(current_smok == smoking_rnaseq, na.rm = TRUE)
  )

print(clinical_comparison)
print(sample_manifest |> dplyr::count(maternal_asthma, maternal_asthma_rnaseq))

stopifnot(nrow(sample_manifest) == 31, !anyNA(sample_manifest$methylation_gsm),
          !anyNA(sample_manifest$rnaseq_gsm))

# comparar con el manifiesto definitivo que contiene los identificadores srr
ruta_manifest <- file.path(datadir, "multiomics_sample_manifest_n31_with_srr.csv")
stopifnot(file.exists(ruta_manifest))

manifest_final <- read.csv(ruta_manifest, stringsAsFactors = FALSE)

stopifnot(
  nrow(manifest_final) == 31,
  setequal(sample_manifest$geo_id, manifest_final$geo_id),
  setequal(sample_manifest$rnaseq_gsm, manifest_final$rnaseq_gsm),
  setequal(sample_manifest$methylation_gsm, manifest_final$methylation_gsm)
)

# 4. resumir las caracteristicas demograficas
cohorte <- selected_samples |>
  dplyr::mutate(age = as.numeric(age), bmi = as.numeric(bmi))

resumen_demografico <- cohorte |>
  dplyr::group_by(asthma) |>
  dplyr::summarise(
    n = dplyr::n(),
    mean_age = mean(age, na.rm = TRUE),
    sd_age = sd(age, na.rm = TRUE),
    mean_bmi = mean(bmi, na.rm = TRUE),
    sd_bmi = sd(bmi, na.rm = TRUE),
    female = sum(Sex == "Female", na.rm = TRUE),
    male = sum(Sex == "Male", na.rm = TRUE),
    non_smokers = sum(current_smok == "No", na.rm = TRUE),
    .groups = "drop"
  )

print(resumen_demografico)

# funciones de formato para ambas tablas
fmt_p <- function(p) if (is.na(p)) "NA" else format.pval(p, digits = 3, eps = 0.001)
fmt_pct <- function(n, total) if (total > 0) sprintf("%d (%.0f%%)", n, 100 * n / total) else "NA"
fmt_iqr <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (!length(x)) return("NA")
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  sprintf("%.1f [%.1f-%.1f]", q[2], q[1], q[3])
}

# comparar edad, bmi y sexo
p_age <- wilcox.test(age ~ asthma, data = cohorte, exact = FALSE)$p.value
p_bmi <- wilcox.test(bmi ~ asthma, data = cohorte, exact = FALSE)$p.value
p_sex <- fisher.test(table(cohorte$asthma, cohorte$Sex))$p.value

a <- resumen_demografico |> dplyr::filter(asthma == "Asthma")
c <- resumen_demografico |> dplyr::filter(asthma == "Control")

table_4 <- tibble(
  Characteristic = c("Participants, n", "Age, years (mean ± SD)",
                     "BMI, kg/m² (mean ± SD)", "Female, n (%)",
                     "Male, n (%)", "Current non-smoker, n (%)"),
  Asthma = c(as.character(a$n), sprintf("%.1f ± %.1f", a$mean_age, a$sd_age),
             sprintf("%.1f ± %.1f", a$mean_bmi, a$sd_bmi),
             fmt_pct(a$female, a$n), fmt_pct(a$male, a$n),
             fmt_pct(a$non_smokers, a$n)),
  Control = c(as.character(c$n), sprintf("%.1f ± %.1f", c$mean_age, c$sd_age),
              sprintf("%.1f ± %.1f", c$mean_bmi, c$sd_bmi),
              fmt_pct(c$female, c$n), fmt_pct(c$male, c$n),
              fmt_pct(c$non_smokers, c$n)),
  `p-value` = c("—", fmt_p(p_age), fmt_p(p_bmi), fmt_p(p_sex), "—", "—")
)

print(table_4, n = Inf)

# 5. resumir las caracteristicas clinicas
# convertir fev1 de proporcion a porcentaje
valores_fev1 <- as.numeric(selected_samples$fev1_pct)
stopifnot(all(is.na(valores_fev1) | (valores_fev1 >= 0 & valores_fev1 <= 2)))

clinical_data <- selected_samples |>
  dplyr::mutate(
    fev1_percent = as.numeric(fev1_pct) * 100,
    dplyr::across(dplyr::all_of(c("feno", "blood_eo_abs", "fev1_abs", "fvc_abs", "ige")), as.numeric)
  )

variables <- c("feno", "blood_eo_abs", "fev1_percent", "fev1_abs", "fvc_abs", "ige")
etiquetas <- c("FeNO (ppb)", "Blood eosinophils", "FEV1 (% predicted)",
               "FEV1 (L)", "FVC (L)", "Total IgE")

# comparar variables continuas con mann-whitney
table_5 <- purrr::map2_dfr(variables, etiquetas, function(variable, etiqueta) {
  x <- clinical_data[[variable]][clinical_data$asthma == "Asthma"]
  y <- clinical_data[[variable]][clinical_data$asthma == "Control"]
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  
  tibble(
    Characteristic = paste0(etiqueta, ", median [Q1-Q3]"),
    Asthma = fmt_iqr(x),
    Control = fmt_iqr(y),
    `p-value` = if (length(x) >= 2 && length(y) >= 2)
      fmt_p(wilcox.test(x, y, exact = FALSE)$p.value) else "NA"
  )
})

# incluir antecedentes de asma materna
maternal <- table(
  factor(clinical_data$asthma, levels = c("Asthma", "Control")),
  factor(clinical_data[["maternal asthma"]], levels = c("No", "Yes"))
)

p_maternal <- if (all(rowSums(maternal) > 0)) fisher.test(maternal)$p.value else NA_real_

table_5 <- dplyr::bind_rows(table_5, tibble(
  Characteristic = "Maternal asthma: Yes, n (%)",
  Asthma = fmt_pct(maternal["Asthma", "Yes"], sum(maternal["Asthma", ])),
  Control = fmt_pct(maternal["Control", "Yes"], sum(maternal["Control", ])),
  `p-value` = fmt_p(p_maternal)
))

# conservar las categorias originales de step
categorias_step <- sort(unique(as.character(clinical_data$step[!is.na(clinical_data$step)])))

if (length(categorias_step) > 0) {
  tabla_step <- table(
    factor(clinical_data$asthma, levels = c("Asthma", "Control")),
    factor(as.character(clinical_data$step), levels = categorias_step)
  )
  
  p_step <- if (all(rowSums(tabla_step) > 0) && ncol(tabla_step) >= 2)
    fisher.test(tabla_step)$p.value else NA_real_
  
  filas_step <- purrr::map_dfr(seq_along(categorias_step), function(i) {
    categoria <- categorias_step[i]
    
    tibble(
      Characteristic = paste0("Step ", categoria, ", n (%)"),
      Asthma = fmt_pct(tabla_step["Asthma", categoria], sum(tabla_step["Asthma", ])),
      Control = fmt_pct(tabla_step["Control", categoria], sum(tabla_step["Control", ])),
      `p-value` = if (i == 1) fmt_p(p_step) else "—"
    )
  })
  
  table_5 <- dplyr::bind_rows(table_5, filas_step)
}

print(table_5, n = Inf)

# 6. guardar las tablas finales
# exportar tablas con una sola funcion reutilizable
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


readr::write_csv(table_4, file.path(tabdir, "04_final_sample_characteristics_n31.csv"))
readr::write_csv(table_5, file.path(tabdir, "05_final_clinical_characteristics_n31.csv"))

guardar_tabla_metadata(
  table_4, "04_final_sample_characteristics_n31.jpg",
  "Table 4. Demographic characteristics of the final multi-omics cohort",
  "Age and BMI: two-sided Mann-Whitney U test. Sex: Fisher's exact test.",
  alto = 5
)

guardar_tabla_metadata(
  table_5, "05_final_clinical_characteristics_n31.jpg",
  "Table 5. Clinical characteristics of the final multi-omics cohort",
  "Continuous variables: median [Q1-Q3]. Mann-Whitney U tests for continuous variables and Fisher's exact test for categorical variables. Step categories retain their original coding.",
  alto = max(7, 0.42 * nrow(table_5) + 2)
)

stopifnot(
  file.exists(file.path(figdir, "04_final_sample_characteristics_n31.jpg")),
  file.exists(file.path(figdir, "05_final_clinical_characteristics_n31.jpg"))
)
