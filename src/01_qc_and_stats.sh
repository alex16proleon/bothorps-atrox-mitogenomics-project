#!/usr/bin/env bash
# Script: src/01_qc_and_stats.sh
# Descripción: Ejecuta fastp en todas las muestras Paired-End de data/raw/
#              y genera una tabla consolidada con reads, Gb, longitud media y Q30.

set -euo pipefail

THREADS="${1:-16}"
RAW_DIR="data/raw"
TRIM_DIR="results/01_trimmed"
SUMMARY_TSV="results/01_reads_summary.tsv"

mkdir -p "${TRIM_DIR}"

for r1 in "${RAW_DIR}"/*_1.fastq.gz; do
    sample=$(basename "${r1}" _1.fastq.gz)
    r2="${RAW_DIR}/${sample}_2.fastq.gz"

    if [[ ! -f "${r2}" ]]; then
        echo "[WARN] Missing R2 for ${sample}, skipping." >&2
        continue
    fi

    echo "[INFO] Trimming ${sample} with fastp (${THREADS} threads)..."
    fastp \
        --in1 "${r1}" \
        --in2 "${r2}" \
        --out1 "${TRIM_DIR}/${sample}_1.clean.fastq.gz" \
        --out2 "${TRIM_DIR}/${sample}_2.clean.fastq.gz" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --length_required 50 \
        --thread "${THREADS}" \
        --html "${TRIM_DIR}/${sample}_fastp.html" \
        --json "${TRIM_DIR}/${sample}_fastp.json"
done

echo "[INFO] Building consolidated metrics table: ${SUMMARY_TSV}"
python3 - "${TRIM_DIR}" "${SUMMARY_TSV}" << 'PYEOF'
import glob
import json
import os
import sys

trim_dir, out_tsv = sys.argv[1], sys.argv[2]
json_files = sorted(glob.glob(os.path.join(trim_dir, "*_fastp.json")))

header = [
    "Sample_SRR",
    "Raw_Reads_Total", "Raw_Pairs", "Raw_Bases_Gb", "Raw_Mean_Len_R1", "Raw_Mean_Len_R2", "Raw_Q30_Pct",
    "Clean_Reads_Total", "Clean_Pairs", "Clean_Bases_Gb", "Clean_Mean_Len_R1", "Clean_Mean_Len_R2", "Clean_Q30_Pct",
    "Retained_Reads_Pct", "Clean_GC_Pct"
]

rows = []
for jf in json_files:
    sample = os.path.basename(jf).replace("_fastp.json", "")
    with open(jf, "r", encoding="utf-8") as fh:
        d = json.load(fh)
    b = d["summary"]["before_filtering"]
    a = d["summary"]["after_filtering"]
    b_reads, a_reads = b["total_reads"], a["total_reads"]
    retained = (a_reads / b_reads * 100.0) if b_reads else 0.0

    rows.append([
        sample,
        f"{b_reads}", f"{b_reads // 2}", f"{b['total_bases'] / 1e9:.3f}",
        f"{b['read1_mean_length']}", f"{b['read2_mean_length']}", f"{b['q30_rate'] * 100:.2f}",
        f"{a_reads}", f"{a_reads // 2}", f"{a['total_bases'] / 1e9:.3f}",
        f"{a['read1_mean_length']}", f"{a['read2_mean_length']}", f"{a['q30_rate'] * 100:.2f}",
        f"{retained:.2f}", f"{a['gc_content'] * 100:.2f}"
    ])

with open(out_tsv, "w", encoding="utf-8") as out:
    out.write("\t".join(header) + "\n")
    for r in rows:
        out.write("\t".join(r) + "\n")

print(f"[DONE] Saved {len(rows)} samples to {out_tsv}")
PYEOF

column -t -s $'\t' "${SUMMARY_TSV}"
