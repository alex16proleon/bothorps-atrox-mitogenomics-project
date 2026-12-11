#!/usr/bin/env bash
set -euo pipefail

# Limpieza segura (lista blanca) de archivos intermedios pesados de MITGARD
OUT_ROOT="/home/alex/projects/bothorps-atrox-mitogenomics-project/results/02_mitgard_batrox_ref"
PURGE_MAPPED="${1:-}"

if [[ ! -d "${OUT_ROOT}" ]]; then
    printf "[ERROR] Target directory not found: %s\n" "${OUT_ROOT}" >&2
    exit 1
fi

printf "=== DISK USAGE BEFORE CLEANUP ===\n"
du -sh "${OUT_ROOT}" "${OUT_ROOT}"/* 2>/dev/null || true

# Eliminar enlaces simbólicos temporales
rm -rf "${OUT_ROOT}/input_links"

for sample in Ba1 Ba2; do
    sdir="${OUT_ROOT}/${sample}"
    [[ -d "${sdir}" ]] || continue

    # Borrar solo artefactos temporales pesados de SPAdes/Trinity (mantener *_mitogenome.fa y .log)
    rm -rf \
        "${sdir}/${sample}_spades_ENTOEND" \
        "${sdir}/${sample}_spades_LOCAL" \
        "${sdir}/${sample}_trinityGG_ENDTOEND" \
        "${sdir}/${sample}_trinityGG_LOCAL" \
        "${sdir}/${sample}_trinitydenovo_ENDTOEND.Trinity.fasta" \
        "${sdir}/${sample}_trinitydenovo_ENDTOEND.Trinity.fasta.gene_trans_map" \
        "${sdir}/${sample}_trinitydenovo_LOCAL.Trinity.fasta" \
        "${sdir}/${sample}_trinitydenovo_LOCAL.Trinity.fasta.gene_trans_map" \
        "${sdir}/${sample}_contigs.fasta" \
        "${sdir}/consensus.mfa.fasta"

    # Borrar mapped/ SOLO si el usuario pasa explícitamente --purge-mapped tras auditar COX2
    if [[ "${PURGE_MAPPED}" == "--purge-mapped" ]]; then
        rm -rf "${sdir}/mapped"
    fi
done

printf "\n=== DISK USAGE AFTER CLEANUP ===\n"
du -sh "${OUT_ROOT}" "${OUT_ROOT}"/* 2>/dev/null || true
if [[ "${PURGE_MAPPED}" != "--purge-mapped" ]]; then
    printf "[INFO] Preserved */mapped/ temporarily to verify Ba2 COX2 read support.\n"
    printf "       Once COX2 is fixed, run: bash %s --purge-mapped\n" "$0"
fi
