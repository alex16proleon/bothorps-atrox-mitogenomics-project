#!/usr/bin/env python3
"""
Script: src/03_build_mitogenome_tables.py
Descripción: Extrae métricas de los mitogenomas ensamblados por MITGARD (*.fa),
             las cruza con el resumen de fastp (01_reads_summary.tsv) y con los
             metadatos geográficos, generando tablas TSV listas para el informe.
"""

import csv
import glob
import os
import sys
from pathlib import Path

REF_FASTA = Path("/home/pc/alex/Bjararaca_mitogenome_ref.fasta")
READS_TSV = Path("results/01_reads_summary.tsv")
MITGARD_DIR = Path("results/02_mitgard")
OUT_ASM_TSV = Path("results/03_mitogenome_assembly_stats.tsv")
OUT_MASTER_TSV = Path("results/04_master_project_table.tsv")

# Metadatos curados de NCBI SRA/BioSample (ahora con SRR26825355 resuelto)
METADATA = {
    "SRR26825355": {
        "Experiment": "SRX22522029",
        "BioSample": "SAMN38250444",
        "Location": "Brazil: Acre, Sena Madureira (RESEX Cazumba-Iracema)",
        "Sex_Age": "Female / NA",
        "Tissue": "Left veniniferous complex",
        "Selection": "TruSeq Stranded mRNA",
        "Platform": "Illumina HiSeq 1500",
    },
    "SRR19582219": {
        "Experiment": "SRX15633999",
        "BioSample": "SAMN28768753",
        "Location": "Peru: Madre de Dios (Estacion Biologica Los Amigos)",
        "Sex_Age": "Female / NA",
        "Tissue": "Venom Gland (Boat0365)",
        "Selection": "PolyA / other",
        "Platform": "Illumina HiSeq 4000",
    },
    "SRR13153638": {
        "Experiment": "SRX9593821",
        "BioSample": "SAMN16930329",
        "Location": "Missing (Instituto Butantan)",
        "Sex_Age": "Female / Adult",
        "Tissue": "Venom Gland (SB0069CVL)",
        "Selection": "RANDOM (TruSeq Stranded)",
        "Platform": "Illumina HiSeq 1500",
    },
    "SRR1953003": {
        "Experiment": "SRX974376",
        "BioSample": "SAMN03453198",
        "Location": "Brazil: Belterra, Para (Tapajos National Forest)",
        "Sex_Age": "Female / Adult",
        "Tissue": "Venom Gland (BATXF24E)",
        "Selection": "PolyA",
        "Platform": "Illumina HiSeq 1500",
    },
}


def parse_fasta_stats(fasta_path: Path) -> dict:
    """Lee un archivo FASTA en una sola pasada O(n) y calcula métricas básicas."""
    seqs = []
    current = []
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    seqs.append("".join(current).upper())
                    current = []
            else:
                current.append(line)
        if current:
            seqs.append("".join(current).upper())

    full_seq = "".join(seqs)
    total_len = len(full_seq)
    n_count = full_seq.count("N")
    a_count = full_seq.count("A")
    t_count = full_seq.count("T")
    g_count = full_seq.count("G")
    c_count = full_seq.count("C")
    valid_bases = a_count + t_count + g_count + c_count
    gc_pct = ((g_count + c_count) / valid_bases * 100.0) if valid_bases else 0.0
    n_pct = (n_count / total_len * 100.0) if total_len else 0.0

    return {
        "num_scaffolds": len(seqs),
        "total_len_bp": total_len,
        "valid_bases_bp": valid_bases,
        "n_count": n_count,
        "n_pct": n_pct,
        "gc_pct": gc_pct,
    }


def main() -> None:
    if not REF_FASTA.is_file():
        sys.exit(f"[ERROR] Reference FASTA not found: {REF_FASTA}")

    ref_stats = parse_fasta_stats(REF_FASTA)
    ref_len = ref_stats["total_len_bp"]

    # Cargar métricas de fastp si existen
    reads_map = {}
    if READS_TSV.is_file():
        with open(READS_TSV, "r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                reads_map[row["Sample_SRR"]] = row

    # Buscar los ensamblajes finales *_mitogenome.fa
    fa_files = sorted(glob.glob(str(MITGARD_DIR / "*" / "*_mitogenome.fa")))
    if not fa_files:
        sys.exit(f"[ERROR] No *_mitogenome.fa files found under {MITGARD_DIR}")

    asm_rows = []
    master_rows = []

    for fa in fa_files:
        fa_path = Path(fa)
        sample = fa_path.name.replace("_mitogenome.fa", "")
        st = parse_fasta_stats(fa_path)
        cov_vs_ref = (st["valid_bases_bp"] / ref_len * 100.0) if ref_len else 0.0

        asm_rows.append({
            "Sample_SRR": sample,
            "Scaffolds": st["num_scaffolds"],
            "Assembly_Len_bp": st["total_len_bp"],
            "Valid_Bases_bp": st["valid_bases_bp"],
            "N_Bases": st["n_count"],
            "N_Pct": f"{st['n_pct']:.2f}",
            "GC_Pct": f"{st['gc_pct']:.2f}",
            "Ref_Len_bp": ref_len,
            "Completeness_vs_Ref_Pct": f"{cov_vs_ref:.2f}",
            "Assembly_File": str(fa_path),
        })

        meta = METADATA.get(sample, {})
        rd = reads_map.get(sample, {})

        master_rows.append({
            "Sample_SRR": sample,
            "Experiment": meta.get("Experiment", "NA"),
            "BioSample": meta.get("BioSample", "NA"),
            "Location": meta.get("Location", "NA"),
            "Selection": meta.get("Selection", "NA"),
            "Platform": meta.get("Platform", "NA"),
            "Raw_Pairs": rd.get("Raw_Pairs", "NA"),
            "Raw_Bases_Gb": rd.get("Raw_Bases_Gb", "NA"),
            "Clean_Pairs": rd.get("Clean_Pairs", "NA"),
            "Clean_Bases_Gb": rd.get("Clean_Bases_Gb", "NA"),
            "Clean_Q30_Pct": rd.get("Clean_Q30_Pct", "NA"),
            "Assembly_Len_bp": st["total_len_bp"],
            "Valid_Bases_bp": st["valid_bases_bp"],
            "N_Pct": f"{st['n_pct']:.2f}",
            "Mito_GC_Pct": f"{st['gc_pct']:.2f}",
            "Completeness_vs_Ref_Pct": f"{cov_vs_ref:.2f}",
        })

    # Guardar Tabla 1: Estadísticas de ensamblaje
    with open(OUT_ASM_TSV, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(asm_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(asm_rows)

    # Guardar Tabla 2: Tabla maestra del proyecto
    with open(OUT_MASTER_TSV, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(master_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(master_rows)

    print(f"[DONE] Saved {OUT_ASM_TSV} and {OUT_MASTER_TSV}")


if __name__ == "__main__":
    main()
