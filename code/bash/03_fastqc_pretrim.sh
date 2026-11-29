#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/../.."

# 1. comprobar que fastqc y multiqc estén disponibles
command -v fastqc >/dev/null 2>&1 || { echo "ERROR: FastQC no está instalado."; exit 1; }
command -v multiqc >/dev/null 2>&1 || { echo "ERROR: MultiQC no está instalado."; exit 1; }

# 2. definir la lista de muestras y el directorio de salida
SAMPLE_LIST="${1:-samples.txt}"
QC_DIR="${2:-results/qc/pretrim}"

[[ -f "$SAMPLE_LIST" ]] || { echo "ERROR: No existe $SAMPLE_LIST"; exit 1; }

mkdir -p "$QC_DIR" data/raw_fastq/.fastqc_tmp

# 3. seleccionar únicamente los archivos FASTQ indicados
FASTQS=()

while IFS= read -r SRR || [[ -n "$SRR" ]]; do
    [[ -z "$SRR" || "$SRR" == \#* ]] && continue

    FASTQ="data/raw_fastq/${SRR}.fastq"

    [[ -s "$FASTQ" ]] || { echo "ERROR: No existe $FASTQ"; exit 1; }

    FASTQS+=("$FASTQ")
done < "$SAMPLE_LIST"

[[ ${#FASTQS[@]} -gt 0 ]] || { echo "ERROR: No hay muestras para analizar"; exit 1; }

# 4. ejecutar FastQC antes del trimming
fastqc --nogroup --threads 4 --dir data/raw_fastq/.fastqc_tmp --outdir "$QC_DIR" "${FASTQS[@]}"

# 5. generar el informe MultiQC
multiqc "$QC_DIR" --outdir "$QC_DIR" --filename multiqc_pretrim.html

echo "Control de calidad pre-trimming finalizado."
