# Ejecutar desde la carpeta principal del proyecto.
#!/usr/bin/env bash
set -euo pipefail

# 1. definir las rutas y los parámetros de salmon
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$PROJECT_DIR"

MODE="${1:-}"

REF_DIR="data/references/indexes/salmon"
TRANSCRIPTS="data/references/transcriptome/Homo_sapiens.GRCh38.cdna.all.fa.gz"

GENOME="data/references/genome/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
GENTROME="${REF_DIR}/gentrome_GRCh38_115.fa"
DECOYS="${REF_DIR}/decoys_GRCh38_115.txt"
INDEX="${REF_DIR}/salmon_GRCh38_115_decoy_k21"

INPUT_DIR="data/trimmed_fastq"
OUTPUT_DIR="results/pseudoalignment/salmon_quant_final"


# 2. construir el índice decoy-aware utilizando memoria limitada
if [[ "$MODE" == "index" ]]; then

  mkdir -p "$REF_DIR"

  stop_error() { echo "ERROR: $1"; exit 1; }

  [[ -s "$TRANSCRIPTS" ]] || stop_error "falta el transcriptoma"
  [[ -s "$GENOME" ]] || stop_error "falta el genoma"

  # generar la lista de secuencias decoy
  if [[ ! -s "$DECOYS" ]]; then
    awk '/^>/{sub(/^>/, "", $1); print $1}' "$GENOME" > "$DECOYS"
  fi

  echo "Número de secuencias decoy:"
  wc -l "$DECOYS"

  # combinar el transcriptoma con el genoma
  if [[ ! -s "$GENTROME" ]]; then

    TEMP="${GENTROME}.partial"

    gzip -dc "$TRANSCRIPTS" > "$TEMP"
    printf '\n' >> "$TEMP"
    cat "$GENOME" >> "$TEMP"

    mv "$TEMP" "$GENTROME"
  fi

  # construir el índice y almacenar los archivos temporales en backups
  if [[ ! -e "$INDEX" ]]; then

    mkdir -p "${REF_DIR}/build_tmp"

    salmon index \
      -t "$GENTROME" \
      -d "$DECOYS" \
      -i "$INDEX" \
      -k 21 \
      -m 15 \
      -p 1 \
      --ramLimit 2 \
      --tmpdir "${REF_DIR}/build_tmp" \
      --sshashTmpDir "${REF_DIR}/build_tmp/sshash"

  fi

  # verificar que el índice contiene secuencias decoy
  [[ -s "${INDEX}/info.json" ]] || stop_error "índice incompleto"

  grep -Eq '"num_decoys"[[:space:]]*:[[:space:]]*[1-9][0-9]*' "${INDEX}/info.json" || {
    stop_error "el índice no contiene secuencias decoy"
  }

  echo "=== Índice decoy-aware generado correctamente ==="
  exit 0
fi

# 3. cuantificar las muestras mediante selective alignment
if [[ "$MODE" == "quant" ]]; then
# seleccionar la lista de muestras para la cuantificación
  SAMPLE_LIST="${2:-samples.txt}"
  [[ -s "$SAMPLE_LIST" ]] || { echo "ERROR: falta $SAMPLE_LIST"; exit 1; }

  [[ -s "${INDEX}/info.json" ]] || { echo "ERROR: falta el índice decoy-aware"; exit 1; }

  grep -Eq '"num_decoys"[[:space:]]*:[[:space:]]*[1-9][0-9]*' "${INDEX}/info.json" || {
    echo "ERROR: índice sin secuencias decoy"
    exit 1
  }

  mkdir -p "$OUTPUT_DIR"

  while IFS= read -r sample || [[ -n "$sample" ]]; do

    [[ -z "$sample" || "$sample" == \#* ]] && continue
    [[ "$sample" =~ ^SRR[0-9]+$ ]] || { echo "ERROR: muestra no válida: $sample"; exit 1; }

    INPUT="${INPUT_DIR}/${sample}_final.fastq.gz"
    OUTPUT="${OUTPUT_DIR}/${sample}"

    [[ -s "$INPUT" ]] || { echo "ERROR: falta $INPUT"; exit 1; }

    if [[ -s "${OUTPUT}/quant.sf" ]]; then
      echo "${sample} ya cuantificado. Se omite."
      continue
    fi

    echo "Cuantificando ${sample} ..."

    salmon quant \
      -i "$INDEX" \
      -r "$INPUT" \
      -l U \
      --fldMean 250 \
      --fldSD 25 \
      -p 4 \
      -o "$OUTPUT"

    echo "=== Completado: ${sample} ==="

  done < "$SAMPLE_LIST"

  echo "=== Cuantificación finalizada ==="
  exit 0
fi

echo "Uso: bash code/bash/06_salmon.sh index|quant"
exit 1
