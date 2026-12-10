#!/usr/bin/env bash
# Script: src/download_bothrops_sra.sh
# Descripción: Descarga idempotente de las 4 librerías RNA-seq de Bothrops atrox
#              desde NCBI SRA, extracción paralela a FASTQ y compresión con pigz.

set -euo pipefail

THREADS="${1:-8}"
OUT_DIR="data/raw"
TMP_DIR="data/raw/sra_tmp"
LOG_FILE="results/download_manifest.tsv"

# Lista de accesiones: prefetch resuelve tanto SRX (experimento) como SRR (corrida)
ACCESSIONS=(
    "SRX22522029"   # Butantan Institute (~980 MB, TruSeq Stranded mRNA)
    "SRR19582219"   # SRX15633999 - Univ. of Michigan (~2.4 GB, PolyA)
    "SRR13153638"   # SRX9593821  - Instituto Butantan (~1.9 GB, RANDOM)
    "SRR1953003"    # SRX974376   - Instituto Butantan (~1.7 GB, PolyA)
)

mkdir -p "${OUT_DIR}" "${TMP_DIR}" "results"

# Inicializar manifiesto de descarga si no existe
if [[ ! -f "${LOG_FILE}" ]]; then
    printf "Query_Accession\tResolved_SRR\tR1_File\tR2_File\tStatus\n" > "${LOG_FILE}"
fi

for acc in "${ACCESSIONS[@]}"; do
    echo "============================================================"
    echo "[INFO] Processing accession: ${acc}"

    # 1. Descarga robusta del binario .sra (retoma si se corta la red)
    prefetch "${acc}" --max-size 10G -O "${TMP_DIR}"

    # 2. Detectar automáticamente la(s) carpeta(s) SRR generadas por prefetch
    mapfile -t SRR_PATHS < <(find "${TMP_DIR}" -maxdepth 1 -mindepth 1 -type d -name "SRR*" | sort)

    if [[ ${#SRR_PATHS[@]} -eq 0 ]]; then
        echo "[ERROR] No SRR directory found after prefetch for ${acc}." >&2
        exit 1
    fi

    for srr_dir in "${SRR_PATHS[@]}"; do
        srr_id=$(basename "${srr_dir}")
        r1_gz="${OUT_DIR}/${srr_id}_1.fastq.gz"
        r2_gz="${OUT_DIR}/${srr_id}_2.fastq.gz"

        # Idempotencia: saltar si los FASTQ comprimidos ya existen y no están vacíos
        if [[ -s "${r1_gz}" && -s "${r2_gz}" ]]; then
            echo "[SKIP] ${srr_id} already extracted and compressed."
            rm -rf "${srr_dir}"
            continue
        fi

        echo "[INFO] Extracting paired-end FASTQ for ${srr_id} (${THREADS} threads)..."
        fasterq-dump "${srr_dir}" \
            --split-files \
            --threads "${THREADS}" \
            --temp "${TMP_DIR}" \
            --outdir "${OUT_DIR}"

        echo "[INFO] Compressing ${srr_id} FASTQ files with pigz..."
        pigz -p "${THREADS}" -f "${OUT_DIR}/${srr_id}"_*.fastq

        # Liberar inmediatamente el archivo .sra para no duplicar uso de disco
        rm -rf "${srr_dir}"

        printf "%s\t%s\t%s\t%s\tOK\n" "${acc}" "${srr_id}" "${r1_gz}" "${r2_gz}" >> "${LOG_FILE}"
        echo "[DONE] ${srr_id} ready."
    done
done

rmdir "${TMP_DIR}" 2>/dev/null || true

echo "============================================================"
echo "[SUMMARY] All downloads completed. Files in ${OUT_DIR}:"
ls -lh "${OUT_DIR}"/*.fastq.gz
