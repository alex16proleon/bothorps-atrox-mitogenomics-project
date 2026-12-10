#!/usr/bin/env bash
# Script: src/02c_polish_sra_mitogenomes.sh
# Descripción: Pule SNPs e indels de MITGARD habilitando llamado de indels
#              a alta profundidad (-d 10000 -L 10000) con bcftools mpileup.

set -euo pipefail

THREADS=16
IN_FA_DIR="results/02_mitogenomes_input"
TRIM_DIR="results/01_trimmed"
OUT_DIR="results/02_polished"

mkdir -p "${OUT_DIR}"

for srr in SRR13153638 SRR1953003 SRR19582219 SRR26825355; do
    ref_fa="${IN_FA_DIR}/${srr}.fa"
    r1="${TRIM_DIR}/${srr}_1.clean.fastq.gz"
    r2="${TRIM_DIR}/${srr}_2.clean.fastq.gz"
    work_dir="${OUT_DIR}/${srr}"
    polished_fa="${OUT_DIR}/${srr}.fa"

    echo "============================================================"
    echo "[INFO] Polishing ${srr} (SNPs + high-depth INDELs)..."
    mkdir -p "${work_dir}"

    # 1. Indexar ensamblaje propio de MITGARD
    bowtie2-build --quiet "${ref_fa}" "${work_dir}/idx"

    # 2. Mapear lecturas limpias y ordenar BAM en streaming
    bowtie2 -x "${work_dir}/idx" -1 "${r1}" -2 "${r2}" \
        --no-unal --very-sensitive --threads "${THREADS}" \
        2> "${work_dir}/bowtie2.log" \
        | samtools view -@ 4 -bS -F 4 - \
        | samtools sort -@ 4 -o "${work_dir}/${srr}.sorted.bam" -
    samtools index "${work_dir}/${srr}.sorted.bam"

    # 3. Llamar SNPs e INDELs a alta profundidad (-d 10000 -L 10000)
    bcftools mpileup -Ou -f "${ref_fa}" \
        -d 10000 -L 10000 \
        "${work_dir}/${srr}.sorted.bam" \
        | bcftools call -mv --ploidy 1 -Oz -o "${work_dir}/${srr}.vcf.gz"
    bcftools index "${work_dir}/${srr}.vcf.gz"

    # 4. Filtrar variantes con soporte sólido (QUAL>=30, DP>=10) y normalizar
    bcftools view -i 'QUAL>=30 && DP>=10' -Oz -o "${work_dir}/${srr}.pass.vcf.gz" "${work_dir}/${srr}.vcf.gz"
    bcftools index "${work_dir}/${srr}.pass.vcf.gz"

    # 5. Generar consenso pulido
    bcftools consensus -f "${ref_fa}" "${work_dir}/${srr}.pass.vcf.gz" > "${polished_fa}"

    n_snps=$(bcftools view -H -v snps "${work_dir}/${srr}.pass.vcf.gz" | wc -l)
    n_indels=$(bcftools view -H -v indels "${work_dir}/${srr}.pass.vcf.gz" | wc -l)
    echo "[DONE] ${srr} polished (${n_snps} SNPs, ${n_indels} INDELs corrected)."
done

cp -f "${IN_FA_DIR}/Ba_PM.fa" "${OUT_DIR}/Ba_PM.fa"
cp -f "${IN_FA_DIR}/Ba_24h.fa" "${OUT_DIR}/Ba_24h.fa"
