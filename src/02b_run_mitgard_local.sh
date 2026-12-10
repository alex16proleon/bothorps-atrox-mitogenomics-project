#!/usr/bin/env bash
# Script: src/02b_run_mitgard_local.sh
# Descripción: Ensambla los mitogenomas de Ba1 (Ba_PM) y Ba2 (Ba_24h) a partir
#              de lecturas ribodeplecionadas usando MITGARD.py (30 núcleos, 100G RAM).

set -euo pipefail

MITGARD_BIN="/home/pc/miniconda3/envs/mitgard_env/bin/MITGARD.py"
REF_FASTA="/home/pc/alex/Bjararaca_mitogenome_ref.fasta"
IN_DIR="/home/pc/bothrops-mitogenomics-project/data/raw/ribodepleted_fastq"
OUT_ROOT="/home/pc/bothrops-mitogenomics-project/results/02_mitgard"

THREADS=30
MAX_MEM="100G"

# Mapa asociativo: [prefijo_archivo]="Nombre_de_salida"
declare -A SAMPLE_MAP=(
    ["Ba1"]="Ba_PM"
    ["Ba2"]="Ba_24h"
)

# Pre-flight checks
if [[ ! -f "${MITGARD_BIN}" ]]; then
    echo "[ERROR] MITGARD.py not found at ${MITGARD_BIN}" >&2
    exit 1
fi
if [[ ! -f "${REF_FASTA}" ]]; then
    echo "[ERROR] Reference FASTA not found at ${REF_FASTA}" >&2
    exit 1
fi

mkdir -p "${OUT_ROOT}"

for prefix in "Ba1" "Ba2"; do
    out_name="${SAMPLE_MAP[${prefix}]}"
    r1="${IN_DIR}/${prefix}_ribodepleted_R1.fastq.gz"
    r2="${IN_DIR}/${prefix}_ribodepleted_R2.fastq.gz"
    sample_dir="${OUT_ROOT}/${out_name}"

    if [[ ! -f "${r1}" || ! -f "${r2}" ]]; then
        echo "[ERROR] Missing FASTQ files for ${prefix} in ${IN_DIR}" >&2
        exit 1
    fi

    # Idempotencia: saltar si ya existe el ensamblaje final *_mitogenome.fa
    if [[ -s "${sample_dir}/${out_name}_mitogenome.fa" ]]; then
        echo "[SKIP] ${out_name} already assembled at ${sample_dir}/${out_name}_mitogenome.fa"
        continue
    fi

    echo "============================================================"
    echo "[INFO] Running MITGARD: ${prefix} -> ${out_name} (${THREADS} cores, ${MAX_MEM} RAM)..."
    mkdir -p "${sample_dir}"

    (
        cd "${sample_dir}"
        python3 "${MITGARD_BIN}" \
            -s "${out_name}" \
            -R "${REF_FASTA}" \
            -1 "${r1}" \
            -2 "${r2}" \
            -c "${THREADS}" \
            -M "${MAX_MEM}"
    )

    echo "[DONE] MITGARD finished for ${out_name}."
done

echo "============================================================"
echo "[SUMMARY] All 6 mitogenome assemblies in ${OUT_ROOT}:"
ls -lh "${OUT_ROOT}"/*/*_mitogenome.fa
