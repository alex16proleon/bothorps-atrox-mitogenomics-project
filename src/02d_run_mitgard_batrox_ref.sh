#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Re-assemble Ba1 and Ba2 mitogenomes with MITGARD using a conspecific
# Bothrops atrox reference (SRR31297167) and rRNA-depleted (18S/28S) reads.
# ==============================================================================

PROJECT_DIR="/home/alex/projects/bothorps-atrox-mitogenomics-project"
RAW_REF_FA="${PROJECT_DIR}/SRR31297167_mito_complete.fa"
CLEAN_REF_FA="${PROJECT_DIR}/data/ref/SRR31297167_Batrox_clean.fa"
READS_DIR="/media/alex/Disco local/Sequences/Bothrops_atrox_transcriptome/02_clean_data/ribodepleted_fastq"
OUT_ROOT="${PROJECT_DIR}/results/02_mitgard_batrox_ref"
LINK_DIR="${OUT_ROOT}/input_links"

# Aislamiento del entorno Conda 'mitocondria' sin depender de 'conda activate'
ENV_BIN="/home/alex/miniconda3/envs/mitocondria/bin"
export PATH="${ENV_BIN}:${PATH}"
MITGARD_BIN="${ENV_BIN}/MITGARD.py"

# Presupuesto seguro de recursos (evita OOM-killer durante Trinity/SPAdes)
THREADS=8
MAX_MEM="16G"
SAMPLES=("Ba1" "Ba2")

# ------------------------------------------------------------------------------
# 1. Validación temprana (fail-fast) de binarios, referencia y lecturas
# ------------------------------------------------------------------------------
for req_bin in python3 bowtie2 samtools spades.py; do
    if ! command -v "${req_bin}" >/dev/null 2>&1; then
        printf "[ERROR] Required executable missing from mitocondria env: %s\n" "${req_bin}" >&2
        exit 127
    fi
done

if [[ ! -f "${MITGARD_BIN}" ]]; then
    printf "[ERROR] MITGARD.py not found at: %s\n" "${MITGARD_BIN}" >&2
    exit 127
fi

# Verificar si Trinity está disponible para decidir la combinación de ensambladores
if command -v Trinity >/dev/null 2>&1; then
    ASSEMBLERS="trinity,spades"
else
    ASSEMBLERS="spades"
    printf "[WARN] Trinity not found in mitocondria env; falling back to --assembler spades.\n" >&2
fi

# Garantizar que exista la referencia saneada en data/ref/ (idempotente)
mkdir -p "${PROJECT_DIR}/data/ref" "${OUT_ROOT}" "${LINK_DIR}"
if [[ ! -s "${CLEAN_REF_FA}" ]]; then
    if [[ ! -f "${RAW_REF_FA}" ]]; then
        printf "[ERROR] Reference FASTA not found: %s\n" "${RAW_REF_FA}" >&2
        exit 1
    fi
    awk '
        /^>/ { print ">SRR31297167_Batrox_mtDNA"; next }
        { gsub(/[[:space:]]+/, ""); print toupper($0) }
    ' "${RAW_REF_FA}" > "${CLEAN_REF_FA}"
    printf "[INFO] Generated clean reference: %s\n" "${CLEAN_REF_FA}"
fi

if [[ ! -d "${READS_DIR}" ]]; then
    printf "[ERROR] Ribodepleted reads directory not found (is external drive mounted?): %s\n" "${READS_DIR}" >&2
    exit 1
fi

# ------------------------------------------------------------------------------
# 2. Enlaces simbólicos sin espacios + ejecución aislada de MITGARD por muestra
# ------------------------------------------------------------------------------
for sample in "${SAMPLES[@]}"; do
    src_r1="${READS_DIR}/${sample}_ribodepleted_R1.fastq.gz"
    src_r2="${READS_DIR}/${sample}_ribodepleted_R2.fastq.gz"

    if [[ ! -f "${src_r1}" || ! -f "${src_r2}" ]]; then
        printf "[ERROR] Missing FASTQ pair for %s in: %s\n" "${sample}" "${READS_DIR}" >&2
        exit 1
    fi

    # Enlaces simbólicos sin espacios para evitar fallos en llamadas internas de MITGARD
    link_r1="${LINK_DIR}/${sample}_R1.fastq.gz"
    link_r2="${LINK_DIR}/${sample}_R2.fastq.gz"
    ln -sfn "${src_r1}" "${link_r1}"
    ln -sfn "${src_r2}" "${link_r2}"

    sample_dir="${OUT_ROOT}/${sample}"
    mkdir -p "${sample_dir}"

    printf "\n==============================================================\n"
    printf "[INFO] Running MITGARD | Sample: %s | Ref: B. atrox (SRR31297167)\n" "${sample}"
    printf "[INFO] Assemblers: %s | CPUs: %d | RAM: %s | Low-cov mode: N\n" "${ASSEMBLERS}" "${THREADS}" "${MAX_MEM}"
    printf "==============================================================\n"

    # Subshell (cd ...) para aislar archivos temporales de MITGARD dentro de cada carpeta
    (
        cd "${sample_dir}"
        python3 "${MITGARD_BIN}" \
            -s "${sample}" \
            -1 "${link_r1}" \
            -2 "${link_r2}" \
            -R "${CLEAN_REF_FA}" \
            -a "${ASSEMBLERS}" \
            -L N \
            -c "${THREADS}" \
            -M "${MAX_MEM}" \
            2>&1 | tee "${sample_dir}/${sample}_mitgard_batrox.log"
    )

    printf "[OK] Finished MITGARD for %s.\n" "${sample}"
done

# ------------------------------------------------------------------------------
# 3. Auditoría comparativa post-ensamblaje (B. jararaca ref vs. B. atrox ref)
# ------------------------------------------------------------------------------
QC_TSV="${OUT_ROOT}/qc_comparison_jararaca_vs_batrox.tsv"
printf "assembly_label\tlength_bp\tn_bases\tcompleteness_pct\tn_blocks_count\tmax_n_block_bp\n" > "${QC_TSV}"

audit_fasta() {
    local label="$1"
    local fasta_file="$2"
    if [[ ! -s "${fasta_file}" ]]; then
        printf "%s\tNA\tNA\tNA\tNA\tNA\n" "${label}" >> "${QC_TSV}"
        return
    fi
    # Cálculo vectorizado en una sola pasada sobre el genoma mitocondrial (~17 kb)
    awk -v lbl="${label}" '
        /^>/ { next }
        { gsub(/[[:space:]]+/, ""); seq = seq toupper($0) }
        END {
            len = length(seq)
            tmp = seq
            total_n = gsub(/N/, "", tmp)
            nb = split(seq, blocks, /[^N]+/)
            n_gaps = 0; max_n = 0
            for (i = 1; i <= nb; i++) {
                bl = length(blocks[i])
                if (bl > 0) {
                    n_gaps++
                    if (bl > max_n) max_n = bl
                }
            }
            pct = (len > 0) ? ((len - total_n) / len) * 100.0 : 0.0
            printf "%s\t%d\t%d\t%.2f\t%d\t%d\n", lbl, len, total_n, pct, n_gaps, max_n
        }
    ' "${fasta_file}" >> "${QC_TSV}"
}

audit_fasta "Ref_SRR31297167_Batrox" "${CLEAN_REF_FA}"
audit_fasta "Ba1_prev_Bjararaca_ref" "${PROJECT_DIR}/Ba1_mitogenome.fa"
audit_fasta "Ba1_new_Batrox_ref"     "${OUT_ROOT}/Ba1/Ba1_mitogenome.fa"
audit_fasta "Ba2_prev_Bjararaca_ref" "${PROJECT_DIR}/Ba2_mitogenome.fa"
audit_fasta "Ba2_new_Batrox_ref"     "${OUT_ROOT}/Ba2/Ba2_mitogenome.fa"

printf "\n=== POST-ASSEMBLY QC COMPARISON (B. jararaca vs. B. atrox ref) ===\n"
column -t -s $'\t' "${QC_TSV}"
