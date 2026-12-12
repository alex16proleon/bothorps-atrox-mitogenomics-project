#!/usr/bin/env bash
set -euo pipefail

PROJ="/home/alex/projects/bothorps-atrox-mitogenomics-project"
REF_FA="${PROJ}/data/ref/SRR31297167_Batrox_clean.fa"
export PATH="/home/alex/miniconda3/envs/mitocondria/bin:${PATH}"

printf "=== 1. WHAT IS USING 32 GB INSIDE results/02_mitgard_batrox_ref? ===\n"
du -sh "${PROJ}/results/02_mitgard_batrox_ref"/*/* "${PROJ}/results/02_mitgard_batrox_ref"/*/mapped/* 2>/dev/null | sort -h

pileup_counts() {
    local bam="$1" reg="$2" tgt="$3"
    [[ -f "${bam}.bai" ]] || samtools index "${bam}"
    printf "pos\tref\tdp\tA\tC\tG\tT\tnote\n"
    samtools mpileup -aa -Q 20 -f "${REF_FA}" -r "${reg}" "${bam}" 2>/dev/null | \
    awk -v tgt="${tgt}" '
        {
            pos=$2; ref=toupper($3); dp=$4; b=toupper($5)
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
}

bam_consensus() {
    local bam="$1" reg="$2" min_dp="$3"
    samtools mpileup -aa -Q 20 -f "${REF_FA}" -r "${reg}" "${bam}" 2>/dev/null | \
    awk -v md="${min_dp}" '
        {
            ref=toupper($3); dp=$4; b=toupper($5)
            gsub(/\^./, "", b); gsub(/\$/, "", b)
            while (match(b, /[+-][0-9]+/)) {
                n = substr(b, RSTART+1, RLENGTH-1) + 0
                b = substr(b, 1, RSTART-1) substr(b, RSTART+RLENGTH+n)
            }
            cnt["A"]=cnt["C"]=cnt["G"]=cnt["T"]=0
            for (i=1; i<=length(b); i++) {
                ch = substr(b, i, 1)
                if (ch=="." || ch==",") ch = ref
                if (ch in cnt) cnt[ch]++
            }
            best="N"; best_n=0
            for (k in cnt) if (cnt[k] > best_n) { best_n = cnt[k]; best = k }
            if (dp < md || best_n == 0) best = "N"
            seq = seq best
            if (dp < md) low++
        }
        END { printf "%s (low_dp<%dx: %d bp)\n", seq, md, low+0 }
    '
}

printf "\n=== 2. COX2 PILEUP IN LOCAL BAM (ALLOWS POLY-A SOFT-CLIPPING) ===\n"
for s in Ba1 Ba2; do
    lbam="${PROJ}/results/02_mitgard_batrox_ref/${s}/mapped/${s}_LOCAL_mapped_sorted.bam"
    printf "\n--- %s LOCAL BAM (COX2:8715-8724) ---\n" "${s}"
    pileup_counts "${lbam}" "SRR31297167_Batrox_mtDNA:8715-8724" 8719
done

printf "\n=== 3. READ-SUPPORTED CONSENSUS AT tRNA-Phe (1..65) & CR1 TIP (17265..17297) ===\n"
REF_SEQ="$(grep -v '^>' "${REF_FA}" | tr -d '\n')"
printf "Ref tRNA-Phe (1..65)  : %s\n" "${REF_SEQ:0:65}"
for s in Ba1 Ba2; do
    ebam="${PROJ}/results/02_mitgard_batrox_ref/${s}/mapped/${s}_ENDTOEND_mapped_sorted.bam"
    printf "%s tRNA-Phe (min 5x) : " "${s}"
    bam_consensus "${ebam}" "SRR31297167_Batrox_mtDNA:1-65" 5
done

printf "\nRef CR1 tip (17265..97): %s\n" "${REF_SEQ:17264:33}"
for s in Ba1 Ba2; do
    lbam="${PROJ}/results/02_mitgard_batrox_ref/${s}/mapped/${s}_LOCAL_mapped_sorted.bam"
    printf "%s CR1 tip (min 5x)  : " "${s}"
    bam_consensus "${lbam}" "SRR31297167_Batrox_mtDNA:17265-17297" 5
done
