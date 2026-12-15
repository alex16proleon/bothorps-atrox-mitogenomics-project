#!/usr/bin/env python3
"""
Verify the light-strand replication origin (O_L) stem-loop structure between
tRNA-Asn and tRNA-Cys in SRR31297167_mito_complete.gb, then patch
08_build_tables_and_circular_map.py to annotate O_L and putative O_H1/O_H2 on Fig0.
"""

from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
GB_PATH = REPO_ROOT / "results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb"
SCRIPT_08 = REPO_ROOT / "src/comparative/08_build_tables_and_circular_map.py"

RC_TRANS = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(RC_TRANS)[::-1]


def detect_ol_hairpin(seq: str) -> tuple | None:
    """Busca la repeticion invertida (tallo-bucle) mas fuerte dentro del espaciador WANCY."""
    n = len(seq)
    best = None
    for stem in range(8, min(16, n // 2)):
        for i in range(0, n - 2 * stem - 4):
            left = seq[i:i + stem]
            for j in range(i + stem + 4, n - stem + 1):
                loop_len = j - (i + stem)
                if not (4 <= loop_len <= 18):
                    continue
                right = seq[j:j + stem]
                matches = sum(a == b for a, b in zip(left, revcomp(right)))
                if matches / stem >= 0.85:
                    score = (matches - (stem - matches) * 2, matches / stem, stem)
                    if best is None or score > best[0]:
                        best = (score, matches, stem, loop_len, left, seq[i + stem:j], right)
    return best


def verify_ol() -> tuple[int, int, str]:
    txt = GB_PATH.read_text(encoding="utf-8", errors="ignore")
    seq = "".join(c for c in txt.split("ORIGIN", 1)[1] if c.isalpha()).upper()

    trnas = {}
    for blk in re.findall(r"     tRNA\s+.*?(?=\n     \S|\nORIGIN)", txt, re.S):
        m_loc = re.search(r"(\d+)\.\.>?(\d+)", blk.splitlines()[0])
        m_lbl = re.search(r'/(?:product|gene)="([^"]+)"', blk)
        if not (m_loc and m_lbl):
            continue
        lbl = m_lbl.group(1).lower()
        if "asn" in lbl or "trnn" in lbl:
            trnas["Asn"] = (int(m_loc.group(1)), int(m_loc.group(2)))
        elif "cys" in lbl or "trnc" in lbl:
            trnas["Cys"] = (int(m_loc.group(1)), int(m_loc.group(2)))

    if "Asn" not in trnas or "Cys" not in trnas:
        raise RuntimeError(f"Could not locate tRNA-Asn and tRNA-Cys in {GB_PATH}")

    s_ol = trnas["Asn"][1] + 1
    e_ol = trnas["Cys"][0] - 1
    ol_seq = seq[s_ol - 1:e_ol]
    gc_pct = (ol_seq.count("G") + ol_seq.count("C")) / max(1, len(ol_seq)) * 100.0

    print("=== VERIFICACION DE O_L EN SRR31297167 (CLÚSTER WANCY: tRNA-Asn..tRNA-Cys) ===")
    print(f"  tRNA-Asn : {trnas['Asn'][0]}..{trnas['Asn'][1]}")
    print(f"  O_L      : {s_ol}..{e_ol} ({len(ol_seq)} bp | GC={gc_pct:.1f}%)")
    print(f"  tRNA-Cys : {trnas['Cys'][0]}..{trnas['Cys'][1]}")
    print(f"  Seq (H)  : {ol_seq}")

    hp = detect_ol_hairpin(ol_seq)
    if hp:
        _, matches, stem, loop_len, left, loop, right = hp
        print(f"  Hairpin  : stem={stem} bp ({matches}/{stem} paired), loop={loop_len} nt")
        print(f"             5'-{left} [{loop}] {right}-3'")
    else:
        print("  [WARN] No canonical >=8 bp hairpin detected in spacer; inspect manually.")
    return s_ol, e_ol, ol_seq


def patch_script_08(s_ol: int, e_ol: int) -> None:
    txt = SCRIPT_08.read_text(encoding="utf-8")
    if "putative $O_{H1}$" in txt or "O_H1" in txt:
        print("[OK] 08_build_tables_and_circular_map.py already includes O_H/O_L annotations.")
        return

    # 1. Etiquetar CR1 y CR2 con su rol de origen putativo O_H1 / O_H2
    old_short = 'return lbl.replace(" rRNA", "")'
    new_short = (
        'if lbl == "CR1":\n'
        '            return "CR1 (O_H1)"\n'
        '        if lbl == "CR2":\n'
        '            return "CR2 (O_H2)"\n'
        '        return lbl.replace(" rRNA", "")'
    )
    assert old_short in txt, "Pattern short_label not found in script 08."
    txt = txt.replace(old_short, new_short, 1)

    # 2. Dibujar marcador discreto de O_L en el anillo interno justo en la coordenada verificada
    anchor = "    # 5. Incrustar la ilustracion central"
    ol_mid = 0.5 * (s_ol + e_ol)
    ol_block = f"""    # 4b. Marcar origen verificado de la hebra ligera (O_L) en el espaciador trnAsn..trnCys
    ol_ang = math.radians(bp_to_deg({ol_mid:.1f}))
    ax.plot(
        [0.805 * math.cos(ol_ang), 0.725 * math.cos(ol_ang)],
        [0.805 * math.sin(ol_ang), 0.725 * math.sin(ol_ang)],
        color="#B71C1C", lw=1.2, zorder=6
    )
    ax.scatter(
        [0.81 * math.cos(ol_ang)], [0.81 * math.sin(ol_ang)],
        s=22, color="#B71C1C", edgecolors="white", linewidths=0.5, zorder=7
    )
    ax.text(
        0.695 * math.cos(ol_ang), 0.695 * math.sin(ol_ang),
        r"$O_L$", ha="center", va="center", fontsize=8.2,
        fontweight="bold", color="#B71C1C",
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#B71C1C", lw=0.6, alpha=0.92),
        zorder=8
    )

"""
    assert anchor in txt, "Anchor for step 5 not found in script 08."
    txt = txt.replace(anchor, ol_block + anchor, 1)

    # 3. Actualizar la nota de leyenda de regiones control y pie de figura
    txt = txt.replace(
        'Patch(facecolor="#B71C1C", label="Control regions (CR1, CR2)"),',
        'Patch(facecolor="#B71C1C", label="Control regions (CR1/CR2, putative O_H1/O_H2) & O_L"),',
        1,
    )
    SCRIPT_08.write_text(txt, encoding="utf-8")
    print(f"[OK] Patched 08_build_tables_and_circular_map.py with verified O_L ({s_ol}..{e_ol}) and CR1(O_H1)/CR2(O_H2).")


def main() -> None:
    s_ol, e_ol, _ = verify_ol()
    patch_script_08(s_ol, e_ol)


if __name__ == "__main__":
    main()
