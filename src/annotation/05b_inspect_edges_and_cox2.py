#!/usr/bin/env python3
"""Forensic check for non-ACGT bases, unaligned 5'/3' ends, and Ba2 COX2 stop."""

from collections import Counter
from pathlib import Path
from Bio import SeqIO


def get_cds(gb_path: Path, gene_name: str) -> str:
    """Extract sense nucleotide sequence for a target mitochondrial CDS."""
    rec = SeqIO.read(str(gb_path), "genbank")
    for feat in rec.features:
        if feat.type == "CDS":
            g = feat.qualifiers.get("gene", [""])[0].upper()
            if g == gene_name.upper():
                return str(feat.extract(rec.seq)).upper()
    return ""


def main() -> None:
    proj = Path("/home/alex/projects/bothorps-atrox-mitogenomics-project")
    out = proj / "results/03_annotation/03_batrox_ref"
    ref_seq = str(SeqIO.read(str(proj / "data/ref/SRR31297167_Batrox_clean.fa"), "fasta").seq).upper()

    print("=== 1. ALPHABET & 5'/3' EDGE FORENSICS ===")
    for sid in ("Ba1_new", "Ba2_new"):
        seq = str(SeqIO.read(str(out / f"{sid}_oriented.fa"), "fasta").seq).upper()
        counts = dict(sorted(Counter(seq).items()))
        non_acgt = {k: v for k, v in counts.items() if k not in "ACGT"}
        print(f"\n[{sid}] len={len(seq)} | counts={counts} | non-ACGT={non_acgt or 'NONE'}")
        print(f"  5' (1..75)    : {seq[:75]}")
        print(f"  Ref(1..75)    : {ref_seq[:75]}")
        print(f"  3' (last 90)  : {seq[-90:]}")
        print(f"  Ref(last 90)  : {ref_seq[-90:]}")

    print("\n=== 2. COX2 INTERNAL STOP FORENSICS (TABLE=2) ===")
    ref_cox2 = get_cds(proj / "SRR31297167_mito_complete.gb", "COX2")
    ba1_cox2 = get_cds(out / "Ba1_new_batrox_ref_annotated.gb", "COX2")
    ba2_cox2 = get_cds(out / "Ba2_new_batrox_ref_annotated.gb", "COX2")

    # Comparar codón a codón donde Ba2 presenta parada interna
    for idx in range(0, len(ba2_cox2) - (len(ba2_cox2) % 3), 3):
        c_ba2 = ba2_cox2[idx : idx + 3]
        if c_ba2 in {"TAA", "TAG", "AGA", "AGG"}:
            c_ref = ref_cox2[idx : idx + 3]
            c_ba1 = ba1_cox2[idx : idx + 3]
            aa_pos = (idx // 3) + 1
            print(f"  Internal stop at COX2 nt {idx+1}..{idx+3} (aa #{aa_pos}):")
            print(f"    Ref (SRR31297167): {c_ref}  | context: {ref_cox2[max(0,idx-9):idx+12]}")
            print(f"    Ba1_new          : {c_ba1}  | context: {ba1_cox2[max(0,idx-9):idx+12]}")
            print(f"    Ba2_new          : {c_ba2}  | context: {ba2_cox2[max(0,idx-9):idx+12]}")


if __name__ == "__main__":
    main()
