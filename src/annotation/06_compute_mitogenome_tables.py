#!/usr/bin/env python3
"""
Compute publication-ready mitochondrial gene annotation tables, nucleotide
composition, and strand-skew metrics (AT-skew, GC-skew) directly from
GenBank (.gb) records.
"""

import argparse
import csv
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

STOP_CODONS = {"TAA", "TAG", "AGA", "AGG"}
CR_PATTERN = re.compile(r"(control\s*region|d-?loop|\bcr[12]\b)", re.IGNORECASE)


def compute_base_composition(seq: str) -> Dict[str, float]:
    """Calculate length, base percentages, AT/GC content, and AT/GC skews."""
    s = seq.upper()
    total = len(s)
    if total == 0:
        return {k: 0.0 for k in ("bp", "A", "T", "C", "G", "AT", "GC", "AT_skew", "GC_skew")}

    a_cnt, t_cnt = s.count("A"), s.count("T")
    c_cnt, g_cnt = s.count("C"), s.count("G")
    at_sum = a_cnt + t_cnt
    gc_sum = g_cnt + c_cnt

    return {
        "bp": float(total),
        "A": (a_cnt / total) * 100.0,
        "T": (t_cnt / total) * 100.0,
        "C": (c_cnt / total) * 100.0,
        "G": (g_cnt / total) * 100.0,
        "AT": (at_sum / total) * 100.0,
        "GC": (gc_sum / total) * 100.0,
        "AT_skew": (a_cnt - t_cnt) / at_sum if at_sum else 0.0,
        "GC_skew": (g_cnt - c_cnt) / gc_sum if gc_sum else 0.0,
    }


def classify_gb_feature(feat, cr_counter: int) -> Tuple[str, str, int]:
    """Normalize GenBank feature type and canonical name (PCG, rRNA, tRNA, CR)."""
    ftype = feat.type
    quals = feat.qualifiers
    gene = quals.get("gene", [""])[0]
    prod = quals.get("product", [""])[0]
    note = quals.get("note", [""])[0]
    combined = f"{gene} {prod}".lower()

    if ftype == "CDS":
        return "PCG", (gene or prod or "CDS").upper(), cr_counter
    if ftype == "rRNA":
        if "12s" in combined or "rrns" in combined:
            label = "12S rRNA"
        elif "16s" in combined or "rrnl" in combined:
            label = "16S rRNA"
        else:
            label = prod or gene or "rRNA"
        return "rRNA", label, cr_counter
    if ftype == "tRNA":
        return "tRNA", (prod or gene or "tRNA"), cr_counter
    if ftype == "D-loop" or (ftype == "misc_feature" and CR_PATTERN.search(f"{gene} {prod} {note}")):
        cr_counter += 1
        match = re.search(r"\b(CR[12])\b", f"{gene} {note}", re.IGNORECASE)
        label = match.group(1).upper() if match else f"CR{cr_counter}"
        return "Control_region", label, cr_counter
    return "", "", cr_counter


def process_genbank(gb_path: Path, out_dir: Path) -> None:
    """Export per-feature annotation TSV and per-region composition/skew TSV."""
    record: SeqRecord = SeqIO.read(str(gb_path), "genbank")
    sample_id = record.id or gb_path.stem
    genome_seq = str(record.seq).upper()
    genome_len = len(genome_seq)

    # Extraer solo rasgos anotados biológicos y ordenarlos por posición de inicio
    entries = []
    cr_idx = 0
    for feat in record.features:
        if feat.type in ("source", "gene"):
            continue
        cat, name, cr_idx = classify_gb_feature(feat, cr_idx)
        if not cat:
            continue
        entries.append((int(feat.location.start), int(feat.location.end), cat, name, feat))
    entries.sort(key=lambda x: (x[0], x[1]))

    region_seqs: Dict[str, List[str]] = {
        "PCGs (sense)": [],
        "rRNAs": [],
        "tRNAs": [],
    }
    annot_rows: List[Dict[str, object]] = []

    for idx, (start_0, end_0, cat, name, feat) in enumerate(entries):
        # feat.extract() aplica automáticamente reverse_complement() en la hebra L
        sub_seq = str(feat.extract(record.seq)).upper()
        length_bp = len(sub_seq)
        strand_hl = "H" if feat.location.strand != -1 else "L"

        # Calcular distancia intergénica considerando cierre circular en el último gen
        if idx < len(entries) - 1:
            spacer: object = entries[idx + 1][0] - end_0
        elif record.annotations.get("topology") == "circular" and entries:
            spacer = (genome_len - end_0) + entries[0][0]
        else:
            spacer = "NA"

        aa_len: object = "-"
        start_c, stop_c = "-", "-"
        if cat == "PCG":
            rem = length_bp % 3
            start_c = sub_seq[:3] if length_bp >= 3 else "NA"
            if rem == 0:
                stop_c = sub_seq[-3:]
                aa_len = (length_bp // 3) - (1 if stop_c in STOP_CODONS else 0)
            else:
                tail = sub_seq[-rem:]
                stop_c = f"{tail}{'-' * (3 - rem)}"
                aa_len = length_bp // 3
            region_seqs["PCGs (sense)"].append(sub_seq)
        elif cat == "rRNA":
            region_seqs["rRNAs"].append(sub_seq)
        elif cat == "tRNA":
            region_seqs["tRNAs"].append(sub_seq)
        elif cat == "Control_region":
            region_seqs.setdefault(name, []).append(sub_seq)

        annot_rows.append({
            "Feature": name,
            "Type": cat,
            "Strand": strand_hl,
            "Start": start_0 + 1,
            "End": end_0,
            "Length_bp": length_bp,
            "AA": aa_len,
            "Start_codon": start_c,
            "Stop_codon": stop_c,
            "Intergenic_bp": spacer,
        })

    annot_tsv = out_dir / f"{sample_id}_annotation_table.tsv"
    with annot_tsv.open("w", encoding="utf-8", newline="") as fh:
        cols = [
            "Feature", "Type", "Strand", "Start", "End",
            "Length_bp", "AA", "Start_codon", "Stop_codon", "Intergenic_bp",
        ]
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(annot_rows)

    comp_rows: List[Dict[str, object]] = []
    ordered_regions = [("Mitogenome (H)", genome_seq)] + [
        (k, "".join(v)) for k, v in region_seqs.items() if v
    ]
    for label, seq_str in ordered_regions:
        st = compute_base_composition(seq_str)
        comp_rows.append({
            "Sample": sample_id,
            "Region": label,
            "Length_bp": int(st["bp"]),
            "A_pct": f"{st['A']:.2f}",
            "T_pct": f"{st['T']:.2f}",
            "C_pct": f"{st['C']:.2f}",
            "G_pct": f"{st['G']:.2f}",
            "AT_pct": f"{st['AT']:.2f}",
            "GC_pct": f"{st['GC']:.2f}",
            "AT_skew": f"{st['AT_skew']:+.4f}",
            "GC_skew": f"{st['GC_skew']:+.4f}",
        })

    comp_tsv = out_dir / f"{sample_id}_composition_skew.tsv"
    with comp_tsv.open("w", encoding="utf-8", newline="") as fh:
        cols = [
            "Sample", "Region", "Length_bp", "A_pct", "T_pct",
            "C_pct", "G_pct", "AT_pct", "GC_pct", "AT_skew", "GC_skew",
        ]
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(comp_rows)

    print(f"\n=== {sample_id} ({genome_len:,} bp | {len(annot_rows)} features) ===")
    print(f"  [OK] {annot_tsv.name} | {comp_tsv.name}")
    for row in comp_rows:
        print(
            f"  {row['Region']:<16} | {row['Length_bp']:>6} bp | "
            f"AT={row['AT_pct']:>5}% | AT-skew={row['AT_skew']} | GC-skew={row['GC_skew']}"
        )


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Compute mitogenome annotation and skew tables from GenBank files."
    )
    parser.add_argument("gb_files", nargs="+", type=Path, help="Annotated GenBank (.gb) files.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/03_annotation/03_batrox_ref/tables"),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for gb_file in args.gb_files:
        if not gb_file.is_file():
            sys.exit(f"[ERROR] GenBank file not found: {gb_file}")
        process_genbank(gb_file, args.out_dir)


if __name__ == "__main__":
    main()
