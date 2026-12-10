#!/usr/bin/env python3
"""
Script: src/04_audit_n_blocks.py
Descripción: Localiza las coordenadas exactas de todos los bloques de bases 'N'
             en los mitogenomas ensamblados por MITGARD.
"""

import glob
import re
from pathlib import Path

MITGARD_DIR = Path("results/02_mitgard")
OUT_TSV = Path("results/05_n_blocks_audit.tsv")

def read_single_fasta(path: Path) -> str:
    seq = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)

def main() -> None:
    fa_files = sorted(glob.glob(str(MITGARD_DIR / "*" / "*_mitogenome.fa")))
    rows = []

    for fa in fa_files:
        fa_path = Path(fa)
        sample = fa_path.name.replace("_mitogenome.fa", "")
        seq = read_single_fasta(fa_path)

        # Encontrar bloques continuos de N de longitud >= 5 pb
        for m in re.finditer(r"N{5,}", seq):
            start_1based = m.start() + 1
            end_1based = m.end()
            length = end_1based - start_1based + 1
            rows.append((sample, start_1based, end_1based, length))

    with open(OUT_TSV, "w", encoding="utf-8") as out:
        out.write("Sample_SRR\tStart_bp\tEnd_bp\tBlock_Len_bp\n")
        for r in rows:
            out.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")

    print(f"[DONE] Saved {len(rows)} N-blocks (>=5 bp) to {OUT_TSV}")

if __name__ == "__main__":
    main()
