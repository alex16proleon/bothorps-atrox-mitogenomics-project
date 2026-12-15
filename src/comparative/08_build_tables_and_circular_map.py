#!/usr/bin/env python3
"""
Generate publication tables (Table 1 & Table 2), AA phylogeny layout coordinates,
and a circular mitogenome map of the conspecific Bothrops atrox WGS reference
(SRR31297167) embedding the user's cutout illustration in the center.
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

# ------------------------------------------------------------------------------
# 1. CONSTANTES DEL PROYECTO Y METADATOS DEL PANEL DE 15 MITOGENOMAS
# ------------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[2]
COMP_DIR = REPO_ROOT / "results/comparative_15mito"
MET_DIR = COMP_DIR / "metrics"
TAB_DIR = COMP_DIR / "tables"
FIG_DIR = COMP_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SNAKE_CUTOUT = Path(
    "/home/alex/projects/Transcriptomics-thesis/results/figures/mitogenome/Bothrops_atrox_cutout.png"
)

# Panel depurado de 15 mitogenomas (SRR19582219 excluido por identificacion como B. cf. brazili)
PANEL_15 = [
    ("Bothrops atrox", "SRR31297167", "WGS (reference)", "Amazonia (ref. assembly)",
     "results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb"),
    ("Bothrops atrox", "Ba_24h", "RNA-seq (curated)", "Ucayali/Peru (this study)",
     "results/03_annotation/04_batrox_ref_curated/Ba_24h_curated.gb"),
    ("Bothrops atrox", "Ba_PM", "RNA-seq (curated)", "Ucayali/Peru (this study)",
     "results/03_annotation/04_batrox_ref_curated/Ba_PM_curated.gb"),
    ("Bothrops atrox", "SRR26825355", "RNA-seq (SRA)", "Acre, Brazil",
     "results/03_annotation/02_final_polished/SRR26825355_mito_clean.gb"),
    ("Bothrops atrox", "SRR13153638", "RNA-seq (SRA)", "East Amazonia",
     "results/03_annotation/02_final_polished/SRR13153638_mito_clean.gb"),
    ("Bothrops atrox", "SRR1953003", "RNA-seq (SRA)", "Para, Brazil",
     "results/03_annotation/02_final_polished/SRR1953003_mito_clean.gb"),
    ("Bothrops jararaca", "NC_030760.1", "WGS (GenBank)", "jararaca clade",
     "data/ref/Bjararaca_mitogenome_ref.gb"),
    ("Bothrops insularis", "PX647012.1", "WGS (GenBank)", "jararaca clade",
     "data/comparative_mitogenomes/gb/Bothrops_insularis_PX647012.1.gb"),
    ("Bothrops diporus", "NC_039649.1", "WGS (GenBank)", "neuwiedi clade",
     "data/comparative_mitogenomes/gb/Bothrops_diporus_NC_039649.1.gb"),
    ("Bothrops pubescens", "NC_039648.1", "WGS (GenBank)", "neuwiedi clade",
     "data/comparative_mitogenomes/gb/Bothrops_pubescens_NC_039648.1.gb"),
    ("Bothrops pictus", "CM177830.1", "WGS (GenBank, curated)", "Basal Bothrops (Peru)",
     "data/comparative_mitogenomes/gb/Bothrops_pictus_CM177830.1_annotated.gb"),
    ("Lachesis muta", "NC_081003.1", "WGS (GenBank)", "Crotalinae outgroup",
     "data/comparative_mitogenomes/gb/Lachesis_muta_NC_081003.1.gb"),
    ("Crotalus adamanteus", "NC_041524.1", "WGS (GenBank)", "Crotalinae outgroup",
     "data/comparative_mitogenomes/gb/Crotalus_adamanteus_NC_041524.1.gb"),
    ("Crotalus horridus", "HM641837.1", "WGS (GenBank)", "Crotalinae outgroup",
     "data/comparative_mitogenomes/gb/Crotalus_horridus_HM641837.1.gb"),
    ("Boa constrictor", "NC_007398.1", "WGS (GenBank)", "Boidae outgroup",
     "data/comparative_mitogenomes/gb/Boa_constrictor_NC_007398.1.gb"),
]

RC_TRANS = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(RC_TRANS)[::-1]


def parse_genbank(gb_path: Path) -> tuple[str, list[dict]]:
    """Extrae secuencia completa y lista ordenada de anotaciones GenBank."""
    txt = gb_path.read_text(encoding="utf-8", errors="ignore")
    seq = "".join(c for c in txt.split("ORIGIN", 1)[1] if c.isalpha()).upper()
    feats = []
    for ftype in ("CDS", "rRNA", "tRNA", "D-loop", "misc_feature"):
        pattern = rf"     {ftype}\s+.*?(?=\n     \S|\nORIGIN)"
        for blk in re.findall(pattern, txt, re.S):
            loc = blk.splitlines()[0]
            coords = re.findall(r"(\d+)\.\.>?(\d+)", loc)
            if not coords:
                continue
            start = int(coords[0][0])
            end = int(coords[-1][1])
            is_comp = "complement(" in loc
            lbl_m = re.search(r'/(?:gene|product|note)="([^"]+)"', blk)
            label = lbl_m.group(1).strip() if lbl_m else ftype
            # Ignorar misc_feature que no sean control region / D-loop
            if ftype == "misc_feature" and "control" not in label.lower() and "d-loop" not in label.lower():
                continue
            clean_type = "CR" if ftype in ("D-loop", "misc_feature") else ftype
            sub = "".join(seq[int(a) - 1:int(b)] for a, b in coords)
            if is_comp:
                sub = revcomp(sub)
            feats.append({
                "type": clean_type,
                "label": label,
                "strand": "L" if is_comp else "H",
                "start": start,
                "end": end,
                "length": len(sub),
                "seq": sub,
            })
    feats.sort(key=lambda x: (x["start"], x["end"]))
    return seq, feats


def write_tsv_and_csv(path_stem: Path, header: list[str], rows: list[list]) -> None:
    """Exporta simultaneamente en TSV (bioinformatica) y CSV (Excel/manuscrito)."""
    with open(path_stem.with_suffix(".tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    with open(path_stem.with_suffix(".csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


# ------------------------------------------------------------------------------
# 2. TABLA 1: PANEL DE 15 MITOGENOMAS + NOTA DE EXCLUSION DE SRR19582219
# ------------------------------------------------------------------------------
def build_table1() -> None:
    header = [
        "Species", "Accession_or_Sample", "Data_Source", "Clade_or_Origin",
        "Length_bp", "N_bases", "AT_pct", "GC_pct", "AT_skew", "GC_skew",
        "PCGs", "rRNAs", "tRNAs", "CR_status"
    ]
    rows = []
    for sp, acc, src, origin, rel_gb in PANEL_15:
        seq, feats = parse_genbank(REPO_ROOT / rel_gb)
        a, t, g, c = seq.count("A"), seq.count("T"), seq.count("G"), seq.count("C")
        acgt = a + t + g + c
        n_cnt = len(seq) - acgt
        at_pct = (a + t) / acgt * 100.0
        gc_pct = (g + c) / acgt * 100.0
        at_sk = (a - t) / (a + t)
        gc_sk = (g - c) / (g + c)
        n_pcg = sum(1 for x in feats if x["type"] == "CDS")
        n_rrna = sum(1 for x in feats if x["type"] == "rRNA")
        n_trna = sum(1 for x in feats if x["type"] == "tRNA")
        cr_status = "Complete (WGS)" if src.startswith("WGS") else "Excluded from CR comparison (RNA-seq)"
        rows.append([
            sp, acc, src, origin, len(seq), n_cnt,
            f"{at_pct:.2f}", f"{gc_pct:.2f}", f"{at_sk:+.4f}", f"{gc_sk:+.4f}",
            n_pcg, n_rrna, n_trna, cr_status
        ])
    # Fila explicativa para el registro SRA excluido
    rows.append([
        "Bothrops cf. brazili (EXCLUDED)", "SRR19582219", "RNA-seq (SRA, mislabeled)",
        "Excluded (PRJNA843733; 99.83% CYTB MN296435.1)", "NA", "NA", "NA", "NA",
        "NA", "NA", "NA", "NA", "NA", "Excluded due to taxonomic mislabeling & COX3 frameshift"
    ])
    write_tsv_and_csv(TAB_DIR / "Table1_Study_Panel_15_Mitogenomes", header, rows)
    print(f"[OK] Table 1 written to {TAB_DIR}/Table1_Study_Panel_15_Mitogenomes.{{tsv,csv}}")


# ------------------------------------------------------------------------------
# 3. TABLA 2: ANOTACION DE SRR31297167 (WGS) COMPARADA CON Ba_24h Y Ba_PM
# ------------------------------------------------------------------------------
def detect_stop(seq: str) -> str:
    rem = len(seq) % 3
    if rem == 1 and seq.endswith("T"):
        return "T--"
    if rem == 2 and seq.endswith("TA"):
        return "TA-"
    return seq[-3:] if len(seq) >= 3 else "NA"


def normalize_feat_key(feat: dict) -> str:
    lbl = feat["label"]
    if feat["type"] == "rRNA":
        return "12S rRNA" if "12s" in lbl.lower() else "16S rRNA"
    if feat["type"] == "CR":
        return "CR1" if "1" in lbl or feat["start"] > 10000 else "CR2"
    return lbl


def build_table2() -> tuple[str, list[dict]]:
    ref_seq, ref_feats = parse_genbank(
        REPO_ROOT / "results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb"
    )
    _, f_24h = parse_genbank(
        REPO_ROOT / "results/03_annotation/04_batrox_ref_curated/Ba_24h_curated.gb"
    )
    _, f_pm = parse_genbank(
        REPO_ROOT / "results/03_annotation/04_batrox_ref_curated/Ba_PM_curated.gb"
    )

    # Mapear longitudes de Ba_24h y Ba_PM por orden de aparicion de etiqueta
    def build_len_lookup(flist):
        cnt, mp = {}, {}
        for x in flist:
            k = (x["type"], normalize_feat_key(x))
            cnt[k] = cnt.get(k, 0) + 1
            mp[(k, cnt[k])] = x["length"]
        return mp

    len_24h = build_len_lookup(f_24h)
    len_pm = build_len_lookup(f_pm)

    header = [
        "Order", "Feature", "Type", "Strand", "Start_bp", "End_bp", "Length_bp",
        "Intergenic_bp", "Start_codon", "Stop_codon", "Ba_24h_bp", "Ba_PM_bp"
    ]
    rows = []
    seen = {}
    L_ref = len(ref_seq)
    for idx, f in enumerate(ref_feats):
        k = (f["type"], normalize_feat_key(f))
        seen[k] = seen.get(k, 0) + 1
        occ = (k, seen[k])
        # Calcular espaciador/solapamiento hacia el siguiente elemento (circular)
        nxt = ref_feats[(idx + 1) % len(ref_feats)]
        if idx + 1 < len(ref_feats):
            ig = nxt["start"] - f["end"] - 1
        else:
            ig = (L_ref - f["end"]) + (nxt["start"] - 1)

        start_cod = f["seq"][:3] if f["type"] == "CDS" else "-"
        stop_cod = detect_stop(f["seq"]) if f["type"] == "CDS" else "-"
        rows.append([
            idx + 1, normalize_feat_key(f), f["type"], f["strand"],
            f["start"], f["end"], f["length"], ig, start_cod, stop_cod,
            len_24h.get(occ, "NA"), len_pm.get(occ, "NA")
        ])

    write_tsv_and_csv(TAB_DIR / "Table2_Batrox_WGS_SRR31297167_Annotation", header, rows)
    print(f"[OK] Table 2 written to {TAB_DIR}/Table2_Batrox_WGS_SRR31297167_Annotation.{{tsv,csv}}")
    return ref_seq, ref_feats


# ------------------------------------------------------------------------------
# 4. GEOMETRIA DEL ARBOL AA (15mito_aa_part.treefile) PARA FigS1 EN R
# ------------------------------------------------------------------------------
def export_aa_tree_coords() -> None:
    nwk_path = COMP_DIR / "iqtree/15mito_aa_part.treefile"

    class Node:
        def __init__(self, name="", length=0.0):
            self.name, self.length, self.orig_length = name, length, length
            self.children, self.x, self.y, self.truncated = [], 0.0, 0.0, False

    s = nwk_path.read_text().strip().rstrip(";")
    stack = [Node()]
    for tok in re.findall(r"\(|\)|,|[^(),]+", s):
        if tok == "(":
            ch = Node(); stack[-1].children.append(ch); stack.append(ch)
        elif tok == ",":
            stack.pop(); ch = Node(); stack[-1].children.append(ch); stack.append(ch)
        elif tok == ")":
            stack.pop()
        else:
            if ":" in tok:
                nm, ln = tok.split(":", 1)
                stack[-1].name = nm.strip()
                stack[-1].length = float(ln)
                stack[-1].orig_length = float(ln)
            else:
                stack[-1].name = tok.strip()

    root = stack[0]
    boa = [c for c in root.children if c.name == "Boa_constrictor"][0]
    others = [c for c in root.children if c.name != "Boa_constrictor"]
    crot = Node(name="", length=0.015)
    crot.children = others
    boa.truncated = True
    boa.length = 0.16  # truncado visual desde 0.4561 subst/sitio
    new_root = Node(name="root", length=0.0)
    new_root.children = [crot, boa]

    tips = []
    def collect_tips(nd):
        if not nd.children:
            tips.append(nd)
        else:
            for ch in nd.children:
                collect_tips(ch)
    collect_tips(new_root)
    for i, t in enumerate(tips):
        t.y = float(len(tips) - i)

    def layout(nd, cx):
        nd.x = cx + nd.length
        if nd.children:
            for ch in nd.children:
                layout(ch, nd.x)
            nd.y = sum(ch.y for ch in nd.children) / len(nd.children)
    layout(new_root, 0.0)

    edges, nodes = [], []
    def walk(nd, parent=None):
        nodes.append((nd.name, nd.x, nd.y, int(len(nd.children) == 0), int(nd.truncated), nd.orig_length))
        if parent is not None:
            edges.append((parent.x, nd.x, nd.y, nd.y, "horiz", int(nd.truncated)))
            edges.append((parent.x, parent.x, parent.y, nd.y, "vert", 0))
        for ch in nd.children:
            walk(ch, nd)
    walk(new_root)

    with open(MET_DIR / "07_tree_aa_edges.tsv", "w", encoding="utf-8") as f:
        f.write("x\txend\ty\tyend\ttype\ttruncated\n")
        for e in edges:
            f.write(f"{e[0]:.6f}\t{e[1]:.6f}\t{e[2]:.4f}\t{e[3]:.4f}\t{e[4]}\t{e[5]}\n")
    with open(MET_DIR / "07_tree_aa_nodes.tsv", "w", encoding="utf-8") as f:
        f.write("label\tx\ty\tis_tip\ttruncated\torig_length\n")
        for n in nodes:
            f.write(f"{n[0]}\t{n[1]:.6f}\t{n[2]:.4f}\t{n[3]}\t{n[4]}\t{n[5]:.6f}\n")
    print(f"[OK] AA tree geometry exported to {MET_DIR}/07_tree_aa_*.tsv")


# ------------------------------------------------------------------------------
# 5. MAPA CIRCULAR DE SRR31297167 CON IMAGEN CENTRAL Bothrops_atrox_cutout.png
# ------------------------------------------------------------------------------
def relax_label_angles(angles_deg: list[float], min_gap: float = 7.2, n_iter: int = 300) -> list[float]:
    """Separa iterativamente angulos de etiquetas adyacentes para evitar solapamientos."""
    cs = [(90.0 - a) % 360.0 for a in angles_deg]
    n = len(cs)
    for _ in range(n_iter):
        for i in range(n):
            j = (i + 1) % n
            diff = (cs[j] - cs[i]) % 360.0
            if diff < min_gap:
                shift = 0.5 * (min_gap - diff) + 0.05
                cs[i] = (cs[i] - shift) % 360.0
                cs[j] = (cs[j] + shift) % 360.0
    return [90.0 - c for c in cs]


def plot_circular_map(seq: str, feats: list[dict]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Circle, Patch, Wedge
        import numpy as np
        from PIL import Image
    except ImportError as exc:
        print(f"[WARN] Skipping circular map (missing Python plotting library: {exc}).")
        return

    L = len(seq)
    bp_to_deg = lambda bp: 90.0 - (bp / L) * 360.0

    def short_label(f: dict) -> str:
        lbl = normalize_feat_key(f)
        if f["type"] == "tRNA":
            m = re.search(r"tRNA-([A-Za-z]{3})", lbl)
            return f"trn{m.group(1)}" if m else lbl.replace("tRNA-", "trn")
        if lbl == "CR1":
            return "CR1 (O_H1)"
        if lbl == "CR2":
            return "CR2 (O_H2)"
        return lbl.replace(" rRNA", "")

    def color_for(f: dict) -> str:
        if f["type"] == "CR":
            return "#B71C1C"
        if f["type"] == "rRNA":
            return "#6A1B9A"
        if f["type"] == "tRNA":
            return "#455A64"
        g = f["label"].upper()
        if g.startswith("COX"):
            return "#1B6B93"
        if g.startswith("ATP"):
            return "#8E24AA"
        if g == "CYTB":
            return "#2E8B57"
        return "#D95F02"  # Complejo I (ND1-ND6, ND4L)

    fig, ax = plt.subplots(figsize=(10.5, 10.5), dpi=300)
    ax.set_aspect("equal")
    ax.set_xlim(-1.42, 1.42)
    ax.set_ylim(-1.42, 1.42)
    ax.axis("off")

    # Anillos guia de referencia (H-strand exterior, L-strand interior)
    for rad in (0.99, 0.90, 0.81, 0.67, 0.54):
        ax.add_patch(Circle((0, 0), rad, fill=False, edgecolor="#E0E0E0", linewidth=0.5, zorder=1))

    # Marcas de coordenadas cada 2 kb
    for kb in range(0, L, 2000):
        ang = math.radians(bp_to_deg(kb))
        ax.plot([0.81 * math.cos(ang), 0.785 * math.cos(ang)],
                [0.81 * math.sin(ang), 0.785 * math.sin(ang)], color="#555555", lw=0.7)
        ax.text(0.755 * math.cos(ang), 0.755 * math.sin(ang), f"{kb // 1000} kb",
                ha="center", va="center", fontsize=6.5, color="#444444")

    # 1. Dibujar bloques de genes (H-strand: r=0.90..0.99; L-strand: r=0.81..0.895)
    raw_angles = []
    for f in feats:
        t2 = bp_to_deg(f["start"])
        t1 = bp_to_deg(f["end"])
        r_out = 0.99 if f["strand"] == "H" else 0.895
        width = 0.085
        ax.add_patch(
            Wedge((0, 0), r_out, t1, t2, width=width,
                  facecolor=color_for(f), edgecolor="white", linewidth=0.45, zorder=4)
        )
        raw_angles.append(bp_to_deg(0.5 * (f["start"] + f["end"])))

    # 2. Pista de contenido GC% (ventana 200 bp, paso 20 bp) alrededor de r=0.67
    win, step = 200, 20
    circ_seq = seq + seq[:win]
    mids = np.arange(0, L, step)
    gcs, skews = [], []
    for st in mids:
        sub = circ_seq[st:st + win]
        g_c, c_c = sub.count("G"), sub.count("C")
        gcs.append((g_c + c_c) / win)
        skews.append((g_c - c_c) / (g_c + c_c) if (g_c + c_c) else 0.0)
    gcs = np.array(gcs)
    skews = np.array(skews)
    mean_gc = gcs.mean()
    thetas = np.radians(90.0 - (mids / L) * 360.0)

    r_gc_base = 0.67
    r_gc = r_gc_base + (gcs - mean_gc) * 0.28
    ax.plot(r_gc * np.cos(thetas), r_gc * np.sin(thetas), color="#37474F", lw=0.75, zorder=3)

    # 3. Pista de GC-skew alrededor de r=0.54 (positivo verde, negativo azul-gris)
    r_sk_base = 0.54
    for i in range(len(mids)):
        ang = thetas[i]
        r_val = r_sk_base + skews[i] * 0.095
        col = "#2E8B57" if skews[i] >= 0 else "#5C6BC0"
        ax.plot([r_sk_base * math.cos(ang), r_val * math.cos(ang)],
                [r_sk_base * math.sin(ang), r_val * math.sin(ang)],
                color=col, lw=0.55, alpha=0.8, zorder=3)

    # 4. Etiquetas externas anticolision con conectores sutiles
    adj_angles = relax_label_angles(raw_angles, min_gap=7.2, n_iter=300)
    for f, a_raw, a_adj in zip(feats, raw_angles, adj_angles):
        r_anchor = 0.995 if f["strand"] == "H" else 0.90
        r_mid = 1.045
        r_txt = 1.085
        ar, aa = math.radians(a_raw), math.radians(a_adj)
        ax.plot(
            [r_anchor * math.cos(ar), r_mid * math.cos(ar), r_txt * math.cos(aa)],
            [r_anchor * math.sin(ar), r_mid * math.sin(ar), r_txt * math.sin(aa)],
            color="#90A4AE", lw=0.45, zorder=2
        )
        # Orientar texto radialmente siempre legible de izquierda a derecha
        norm_deg = a_adj % 360.0
        if 90.0 < norm_deg < 270.0:
            rot = norm_deg - 180.0
            ha = "right"
        else:
            rot = norm_deg
            ha = "left"
        fw = "bold" if f["type"] in ("CDS", "CR", "rRNA") else "normal"
        fs = 7.4 if f["type"] in ("CDS", "CR", "rRNA") else 6.1
        ax.text(
            (r_txt + 0.015) * math.cos(aa), (r_txt + 0.015) * math.sin(aa),
            short_label(f), rotation=rot, rotation_mode="anchor",
            ha=ha, va="center", fontsize=fs, fontweight=fw, color=color_for(f)
        )

    # 4b. Marcar origen verificado de la hebra ligera (O_L) en el espaciador trnAsn..trnCys
    ol_ang = math.radians(bp_to_deg(6174.5))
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

    # 5. Incrustar la ilustracion central de Bothrops atrox (conservando proporcion)
    if SNAKE_CUTOUT.is_file():
        img = Image.open(SNAKE_CUTOUT).convert("RGBA")
        iw, ih = img.size
        max_half = 0.26
        if iw >= ih:
            hw, hh = max_half, max_half * (ih / iw)
        else:
            hh, hw = max_half, max_half * (iw / ih)
        ax.imshow(img, extent=(-hw, hw, -hh + 0.09, hh + 0.09), zorder=8)
        y_title = -hh + 0.04
    else:
        y_title = 0.04

    ax.text(0, y_title, "Bothrops atrox", ha="center", va="top",
            fontsize=11.0, fontweight="bold", fontstyle="italic", color="#111111", zorder=9)
    ax.text(0, y_title - 0.065, f"WGS Reference (SRR31297167)\n{L:,} bp | Circular | 0 N\nGC content: {mean_gc*100:.1f}%",
            ha="center", va="top", fontsize=7.2, color="#37474F", zorder=9)

    # Leyenda inferior compacta
    legend_handles = [
        Patch(facecolor="#D95F02", label="Complex I (ND1-ND6, ND4L)"),
        Patch(facecolor="#2E8B57", label="Complex III (CYTB)"),
        Patch(facecolor="#1B6B93", label="Complex IV (COX1-COX3)"),
        Patch(facecolor="#8E24AA", label="Complex V (ATP6, ATP8)"),
        Patch(facecolor="#6A1B9A", label="rRNAs (12S, 16S)"),
        Patch(facecolor="#455A64", label="tRNAs (22)"),
        Patch(facecolor="#B71C1C", label="Control regions (CR1/CR2, putative O_H1/O_H2) & O_L"),
    ]
    ax.legend(
        handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.05),
        ncol=4, frameon=False, fontsize=7.6, handlelength=1.1, columnspacing=1.0
    )
    fig.suptitle(
        "Complete Mitochondrial Genome Architecture of Bothrops atrox (SRR31297167)",
        fontsize=12.5, fontweight="bold", y=0.97, color="#111111"
    )
    ax.text(
        0, -1.36,
        "Outer ring: H-strand genes | Inner gene ring: L-strand genes | Middle trace: GC% (200 bp window) | Inner trace: GC-skew (+ green / - blue)",
        ha="center", va="center", fontsize=7.2, color="#555555", fontstyle="italic"
    )

    stem = FIG_DIR / "Fig0_Circular_Map_Batrox_WGS_SRR31297167"
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".tif"), dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"[OK] Circular map exported to {stem}.{{pdf,png,svg,tif}}")


def main() -> None:
    build_table1()
    ref_seq, ref_feats = build_table2()
    export_aa_tree_coords()
    plot_circular_map(ref_seq, ref_feats)


if __name__ == "__main__":
    main()
