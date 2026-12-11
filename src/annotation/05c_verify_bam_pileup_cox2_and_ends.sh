#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="/home/alex/projects/bothorps-atrox-mitogenomics-project"
REF_GB="${PROJECT_DIR}/SRR31297167_mito_complete.gb"
REF_FA="${PROJECT_DIR}/data/ref/SRR31297167_Batrox_clean.fa"
MITO_BIN="/home/alex/miniconda3/envs/mitocondria/bin"
export PATH="${MITO_BIN}:${PATH}"

# 1. Extraer coordenada exacta (1-based) del SNP de COX2 (nt 679..685) desde el GenBank
BIO_PY="/home/alex/miniconda3/envs/mito_annot/bin/python"
[[ -x "${BIO_PY}" ]] || BIO_PY="/home/alex/miniconda3/envs/phylo_env/bin/python"

read -r COX2_WIN_S COX2_SNP COX2_WIN_E < <(
    "${BIO_PY}" - "${REF_GB}" << 'PYEOF'
import sys
from Bio import SeqIO
rec = SeqIO.read(sys.argv[1], "genbank")
for f in rec.features:
    if f.type == "CDS" and f.qualifiers.get("gene", [""])[0].upper() == "COX2":
        s1 = int(f.location.start) + 1
        print(s1 + 675, s1 + 679, s1 + 684)
        break
PYEOF
)
printf "[INFO] Reference COX2 3'-end window: %d..%d (target A->G pos: %d)\n" \
    "${COX2_WIN_S}" "${COX2_WIN_E}" "${COX2_SNP}"

# 2. Auditar pileup de COX2 y cobertura en extremos 5'/3' para Ba1 y Ba2
for sample in Ba1 Ba2; do
    mdir="${PROJECT_DIR}/results/02_mitgard_batrox_ref/${sample}/mapped"
    printf "\n================ %s (mapped/ audit) ================\n" "${sample}"
    ls -lh "${mdir}"/*.bam 2>/dev/null || { printf "[WARN] No BAM in %s\n" "${mdir}"; continue; }

    # Localizar un BAM ordenado por coordenadas (SO:coordinate) para acceso aleatorio O(log N)
    sorted_bam=""
    for b in "${mdir}"/*.bam; do
        if samtools view -H "${b}" 2>/dev/null | grep -q "SO:coordinate"; then
            sorted_bam="${b}"
            break
        fi
    done

    if [[ -z "${sorted_bam}" ]]; then
        printf "[WARN] No coordinate-sorted BAM found in %s (inspect file list above).\n" "${mdir}"
        continue
    fi

    [[ -f "${sorted_bam}.bai" ]] || samtools index "${sorted_bam}"
    rname="$(samtools idxstats "${sorted_bam}" | awk '$3 > 0 {print $1; exit}')"
    printf "[OK] BAM: %s | Contig: %s\n" "$(basename "${sorted_bam}")" "${rname}"

    # Pileup base a base en el codón roto de COX2 (A/C/G/T exactos sin archivos temporales)
    printf "\n--- COX2 Pileup (%s:%d-%d | target=%d) ---\n" "${rname}" "${COX2_WIN_S}" "${COX2_WIN_E}" "${COX2_SNP}"
    printf "pos\tref\tdepth\tA\tC\tG\tT\tmarker\n"
    samtools mpileup -aa -f "${REF_FA}" -r "${rname}:${COX2_WIN_S}-${COX2_WIN_E}" "${sorted_bam}" 2>/dev/null | \
    awk -v tgt="${COX2_SNP}" '
        {
            pos=$2; ref=toupper($3); dp=$4; b=toupper($5)
            # Limpiar marcadores de inicio/fin de lectura e indels en la cadena de pileup
            gsub(/\^./, "", b); gsub(/\$/, "", b)
            while (match(b, /[+-][0-9]+/)) {
                n = substr(b, RSTART+1, RLENGTH-1) + 0
                b = substr(b, 1, RSTART-1) substr(b, RSTART+RLENGTH+n)
            }
            a=c=g=t=0
            for (i=1; i<=length(b); i++) {
                ch = substr(b, i, 1)
                if (ch=="." || ch==",") ch = ref
                if (ch=="A") a++; else if (ch=="C") c++; else if (ch=="G") g++; else if (ch=="T") t++
            }
            mk = (pos==tgt) ? "<-- AAG/AGG" : ""
            printf "%d\t%s\t%d\t%d\t%d\t%d\t%d\t%s\n", pos, ref, dp, a, c, g, t, mk
        }
    '

    # Cobertura media/min/max en tRNA-Phe (1..65), inicio 12S (66..120) y extremo 3' CR1 (17100..17297)
    printf "\n--- Edge Read Depth Summary ---\n"
    printf "region\tmean_dp\tmin_dp\tmax_dp\tpct_cov_ge5x\n"
    for reg in "tRNA-Phe_1-65:1-65" "12S_start_66-120:66-120" "CR1_3p_17100-17297:17100-17297" "CR1_tip_17270-17297:17270-17297"; do
        lbl="${reg%%:*}"
        rng="${reg##*:}"
        samtools depth -aa -r "${rname}:${rng}" "${sorted_bam}" | \
        awk -v l="${lbl}" '
            { n++; s+=$3; if(n==1 || $3<mn) mn=$3; if($3>mx) mx=$3; if($3>=5) ge5++ }
            END { printf "%s\t%.1f\t%d\t%d\t%.1f%%\n", l, (n?s/n:0), mn+0, mx+0, (n?ge5/n*100:0) }
        '
    done
done
