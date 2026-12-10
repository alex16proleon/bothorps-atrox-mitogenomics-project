#!/usr/bin/env bash
# Script: src/02_run_mitgard.sh
# Descripción: Ensambla mitogenomas a partir de RNA-seq limpio usando MITGARD.py
#              aprovechando 30 núcleos y 100 GB de RAM de la workstation.

set -euo pipefail

MITGARD_BIN="/home/pc/miniconda3/envs/mitgard_env/bin/MITGARD.py"
REF_FASTA="/home/pc/alex/Bjararaca_mitogenome_ref.fasta"
TRIM_DIR="${PWD}/results/01_trimmed"
OUT_ROOT="${PWD}/results/02_mitgard"

THREADS=30
MAX_MEM="100G"

# Pre-flight checks
if [[ ! -f "${MITGARD_BIN}" ]]; then
    echo "[ERROR] MITGARD.py not found at ${MITGARD_BIN}" >&2
    exit 1
fi
if [[ ! -f "${REF_FASTA}" ]]; then
    echo "[ERROR] Reference mitogenome not found at ${REF_FASTA}" >&2
    exit 1
fi

mkdir -p "${OUT_ROOT}"

for r1 in "${TRIM_DIR}"/*_1.clean.fastq.gz; do
    sample=$(basename "${r1}" _1.clean.fastq.gz)
    r2="${TRIM_DIR}/${sample}_2.clean.fastq.gz"
    sample_dir="${OUT_ROOT}/${sample}"

    # Idempotencia: saltar si ya existe el ensamblaje final de esta muestra
    if [[ -d "${sample_dir}" ]] && compgen -G "${sample_dir}/*.fasta" > /dev/null; then
        echo "[SKIP] ${sample} already assembled in ${sample_dir}."
        continue
    fi

    echo "============================================================"
    echo "[INFO] Running MITGARD for ${sample} (${THREADS} cores, ${MAX_MEM} RAM)..."
    mkdir -p "${sample_dir}"

    # Ejecutar dentro de su propia subcarpeta para evitar colisiones de archivos temporales
    (
        cd "${sample_dir}"
        python3 "${MITGARD_BIN}" \
            -s "${sample}" \
            -R "${REF_FASTA}" \
            -1 "${r1}" \
            -2 "${r2}" \
            -c "${THREADS}" \
            -M "${MAX_MEM}"
    )

    echo "[DONE] MITGARD finished for ${sample}."
done

echo "============================================================"
echo "[SUMMARY] Generated mitogenome assemblies:"
find "${OUT_ROOT}" -maxdepth 2 -name "*.fasta" -exec ls -lh {} +
