#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/../.."

# 1. # definir la lista de muestras y los directorios de salida
SAMPLE_LIST="${1:-samples.txt}"
INPUT_DIR="data/trimmed_fastq"
QC_DIR="${2:-results/qc/posttrim_final}"
FASTQC_DIR="${QC_DIR}/fastqc"
REPORT_DIR="${QC_DIR}/multiqc_inputs"

[[ -f "$SAMPLE_LIST" ]] || { echo "ERROR: No existe $SAMPLE_LIST"; exit 1; }

mkdir -p "$FASTQC_DIR" "$REPORT_DIR/fastp" "$REPORT_DIR/cutadapt"

for programa in fastqc multiqc; do
  command -v "$programa" >/dev/null 2>&1 || { echo "ERROR: falta $programa"; exit 1; }
done

# 2. ejecutar fastqc para todas las muestras procesadas
while IFS= read -r sample || [[ -n "$sample" ]]; do

  [[ -z "$sample" || "$sample" == \#* ]] && continue
  [[ "$sample" =~ ^SRR[0-9]+$ ]] || { echo "ERROR: identificador no válido: $sample"; exit 1; }

  INPUT="${INPUT_DIR}/${sample}_final.fastq.gz"

  [[ -s "$INPUT" ]] || { echo "ERROR: falta $INPUT"; exit 1; }

  echo "FastQC final: ${sample}"

  # ejecutar FastQC para la muestra seleccionada
  fastqc --threads 4 --nogroup --outdir "$FASTQC_DIR" "$INPUT"

  # seleccionar los informes correspondientes a la muestra
  FASTP_JSON="results/quality_control/fastp/${sample}_max50_fastp.json"
  CUTADAPT_LOG="results/quality_control/cutadapt/${sample}_final.log"

  # comprobar que los informes existen
  [[ -s "$FASTP_JSON" ]] || { echo "ERROR: falta $FASTP_JSON"; exit 1; }
  [[ -s "$CUTADAPT_LOG" ]] || { echo "ERROR: falta $CUTADAPT_LOG"; exit 1; }

  # copiar únicamente los informes de las muestras seleccionadas
  cp "$FASTP_JSON" "$REPORT_DIR/fastp/"
  cp "$CUTADAPT_LOG" "$REPORT_DIR/cutadapt/"

done < "$SAMPLE_LIST"

# 3. generar un informe MultiQC para las muestras seleccionadas
multiqc "$FASTQC_DIR" "$REPORT_DIR/fastp" "$REPORT_DIR/cutadapt" --outdir "$QC_DIR" --filename multiqc_posttrim_final.html --force

echo "FastQC y MultiQC finalizados."
echo "Informe: ${QC_DIR}/multiqc_posttrim_final.html"
