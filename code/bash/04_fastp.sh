
#!/usr/bin/env bash
set -euo pipefail

# FASE 3: CONTROL DE CALIDAD Y TRIMMING CON FASTP
# Dataset: GSE201955

# Ir al directorio principal del proyecto
cd "$(dirname "$0")/../.."
# definir la lista de muestras
SAMPLE_LIST="${1:-samples.txt}"
[[ -f "$SAMPLE_LIST" ]] || { echo "ERROR: No existe $SAMPLE_LIST"; exit 1; }

# 1. definir las rutas y comprobar las herramientas
RAW_DIR="data/raw_fastq"
TRIM_DIR="data/trimmed_fastq"
FASTP_DIR="results/quality_control/fastp"
CUTADAPT_DIR="results/quality_control/cutadapt"

mkdir -p "$TRIM_DIR" "$FASTP_DIR" "$CUTADAPT_DIR"

for programa in fastp cutadapt; do
  command -v "$programa" >/dev/null 2>&1 || { echo "ERROR: falta $programa"; exit 1; }
done

# 2. definir las secuencias de adaptadores y primers identificados
P5="AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT"
P7="AAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCAGACGTGT"
TRUSEQ_RC="AAGAGCACACGTCTGAACTCCAGTCACCTTGTAATCTCGTATGCCGTCTT"

# 3. procesar todas las muestras indicadas en samples.txt
while IFS= read -r sample || [[ -n "$sample" ]]; do

  [[ -z "$sample" || "$sample" == \#* ]] && continue
  [[ "$sample" =~ ^SRR[0-9]+$ ]] || { echo "ERROR: identificador no válido: $sample"; exit 1; }

  RAW="${RAW_DIR}/${sample}.fastq"
  MAX50="${TRIM_DIR}/${sample}_max50.fastq.gz"
  FINAL="${TRIM_DIR}/${sample}_final.fastq.gz"
  TEMP="${TRIM_DIR}/${sample}_final.partial.fastq.gz"
  LOG="${CUTADAPT_DIR}/${sample}_final.log"

  echo "Procesando ${sample} ..."

  # conservar los resultados existentes de fastp y ejecutar solo si faltan
  if [[ ! -s "$MAX50" ]]; then

    [[ -s "$RAW" ]] || { echo "ERROR: falta $RAW"; exit 1; }

    fastp \
      -i "$RAW" \
      -o "$MAX50" \
      --max_len1 50 \
      -w 2 \
      -h "${FASTP_DIR}/${sample}_max50_fastp.html" \
      -j "${FASTP_DIR}/${sample}_max50_fastp.json"

  else
    echo "fastp ya completado. Se conserva el archivo."
  fi

  # eliminar adaptadores y conservar fragmentos de al menos 31 bp
  if [[ ! -s "$FINAL" ]]; then

    if ! cutadapt \
      -j 2 \
      -e 0.1 \
      -a "${P5};min_overlap=18" \
      -a "${P7};min_overlap=18" \
      -a "${TRUSEQ_RC};min_overlap=18" \
      --minimum-length 31 \
      -o "$TEMP" \
      "$MAX50" > "$LOG" 2>&1; then

      echo "ERROR: Cutadapt falló para ${sample}. Consultar: $LOG"
      tail -n 20 "$LOG"
      exit 1
    fi

    [[ -s "$TEMP" ]] || { echo "ERROR: archivo vacío para ${sample}"; exit 1; }
    mv "$TEMP" "$FINAL"

    echo "Cutadapt completado: ${sample}"

  else
    echo "La versión final ya existe. Se omite."
  fi

done < "$SAMPLE_LIST"

echo "Control de calidad y trimming finalizados."
