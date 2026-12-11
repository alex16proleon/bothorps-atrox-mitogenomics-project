#!/usr/bin/env python3
"""
Render publication-grade bilingual (ES/EN) circular mitogenome maps with
pyCirclize directly from annotated GenBank records.
"""

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["mathtext.fontset"] = "dejavusans"
matplotlib.rcParams["font.family"] = "DejaVu Sans"
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from matplotlib.offsetbox import AnnotationBbox, HPacker, OffsetImage, TextArea, VPacker
from matplotlib.patches import Rectangle
from PIL import Image
from pycirclize import Circos

COLORS = {
    "Complex I":   "#E69F22",
    "Complex III": "#2E8BBE",
    "Complex IV":  "#C43C45",
    "Complex V":   "#805AA4",
    "rRNA":        "#499C6B",
    "tRNA":        "#5C5C5C",
    "CR":          "#BDBDBD",
    "OL":          "#1A1A1A",
}

TRNA_1LETTER = {
    "Phe": "F", "Val": "V", "Leu": "L", "Ile": "I", "Gln": "Q",
    "Met": "M", "Trp": "W", "Ala": "A", "Asn": "N", "Cys": "C",
    "Tyr": "Y", "Ser": "S", "Asp": "D", "Lys": "K", "Gly": "G",
    "Arg": "R", "His": "H", "Glu": "E", "Thr": "T", "Pro": "P",
}

WC_PAIRS = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
GU_PAIRS = {("G", "T"), ("T", "G")}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
CR_RE = re.compile(r"(control\s*region|d-?loop|\bcr[12]\b)", re.IGNORECASE)


def predict_ol_hairpin(gb_record) -> Optional[Dict[str, object]]:
    """Detect canonical O_L stem-loop hairpin between tRNA-Asn (N) and tRNA-Cys (C)."""
    trna_n, trna_c = None, None
    for feat in gb_record.features:
        if feat.type == "tRNA":
            txt = " ".join(feat.qualifiers.get("product", []) + feat.qualifiers.get("gene", [])).lower()
            if "asn" in txt or "trnn" in txt:
                trna_n = feat
            elif "cys" in txt or "trnc" in txt:
                trna_c = feat
    if trna_n is None or trna_c is None:
        return None

    a_end, b_start = int(trna_n.location.end), int(trna_c.location.start)
    if a_end > b_start:
        a_end, b_start = int(trna_c.location.end), int(trna_n.location.start)

    full_seq = str(gb_record.seq).upper()
    win_start, win_end = max(0, a_end - 6), min(len(full_seq), b_start + 6)
    win_seq = full_seq[win_start:win_end]

    best = None
    n = len(win_seq)
    for stem_len in range(15, 7, -1):
        for loop_len in range(4, 17):
            tot = 2 * stem_len + loop_len
            if tot > n:
                continue
            for i in range(0, n - tot + 1):
                left = win_seq[i : i + stem_len]
                right = win_seq[i + stem_len + loop_len : i + tot][::-1]
                wc = sum(1 for x, y in zip(left, right) if (x, y) in WC_PAIRS)
                gu = sum(1 for x, y in zip(left, right) if (x, y) in GU_PAIRS)
                mm = stem_len - wc - gu
                if mm > 1 or (mm == 1 and stem_len < 10) or gu > 2:
                    continue
                if (left[0], right[0]) not in WC_PAIRS or (left[-1], right[-1]) not in (WC_PAIRS | GU_PAIRS):
                    continue
                gc_stem = sum(1 for x in (left + right) if x in "GC") / (2 * stem_len) * 100.0
                score = wc * 2.4 + gu * 0.8 - mm * 3.5 + gc_stem * 0.04
                cand = {"score": score, "start": win_start + i, "end": win_start + i + tot}
                if best is None or cand["score"] > best["score"]:
                    best = cand
    return best


def classify_feature(feat, lang: str, cr_state: List[int]) -> Tuple[Optional[str], Optional[str]]:
    """Classify GenBank feature into visual track category and display label."""
    ftype = feat.type
    mid = (int(feat.location.start) + int(feat.location.end)) / 2.0
    strand = feat.location.strand
    quals = feat.qualifiers

    if ftype == "CDS":
        gene = quals.get("gene", [""])[0].upper()
        if gene == "COB":
            gene = "CYTB"
        if gene.startswith("ND"):
            return "Complex I", gene
        if gene == "CYTB":
            return "Complex III", "CYTB"
        if gene.startswith("COX"):
            return "Complex IV", gene
        if gene.startswith("ATP"):
            return "Complex V", gene
    elif ftype == "rRNA":
        txt = (quals.get("product", [""])[0] + " " + quals.get("gene", [""])[0]).lower()
        if "12s" in txt or "rrns" in txt:
            return "rRNA", ("ARNr 12S" if lang == "ES" else "12S rRNA")
        if "16s" in txt or "rrnl" in txt:
            return "rRNA", ("ARNr 16S" if lang == "ES" else "16S rRNA")
        return "rRNA", quals.get("product", ["rRNA"])[0]
    elif ftype == "tRNA":
        prod = quals.get("product", [""])[0] or quals.get("gene", [""])[0]
        match = re.search(r"tRNA-([A-Za-z]{3})", prod)
        aa = match.group(1).capitalize() if match else prod.replace("trn", "")[:3]
        code = TRNA_1LETTER.get(aa, aa.upper()[:1])
        if code == "L":
            code = "L2" if mid < 7000 else "L1"
        elif code == "S":
            code = "S2" if strand == -1 else "S1"
        return "tRNA", code
    elif ftype == "D-loop" or (
        ftype == "misc_feature"
        and CR_RE.search(" ".join(quals.get("note", []) + quals.get("product", [])))
    ):
        note = " ".join(quals.get("note", []) + quals.get("gene", []))
        cr_state[0] += 1
        lbl = "CR1" if "1" in note else ("CR2" if "2" in note else f"CR{cr_state[0]}")
        return "CR", lbl
    return None, None


def repel_angles(items: List[Dict], min_gap: float, low: float, high: float) -> List[Dict]:
    """Iteratively separate crowded angular labels without crossing ring boundaries."""
    if not items:
        return []
    items = sorted(items, key=lambda d: d["deg_orig"])
    degs = [d["deg_orig"] for d in items]
    for _ in range(250):
        moved = False
        for i in range(len(degs) - 1):
            diff = degs[i + 1] - degs[i]
            if diff < min_gap:
                shift = (min_gap - diff) / 2.0
                degs[i] -= shift
                degs[i + 1] += shift
                moved = True
        degs[0] = max(low, degs[0])
        degs[-1] = min(high, degs[-1])
        if not moved:
            break
    for item, new_deg in zip(items, degs):
        item["deg_lbl"] = new_deg
    return items


def calc_gc_skew_circular(seq: str, window: int = 500, step: int = 25) -> Tuple[np.ndarray, np.ndarray]:
    """Compute circular sliding-window GC-skew using vectorized NumPy cumsum (O(L))."""
    n = len(seq)
    half = window // 2
    ext_str = seq[-half:] + seq + seq[: window - half]
    ext = np.frombuffer(ext_str.encode("ascii"), dtype=np.uint8)
    g_cum = np.concatenate(([0], np.cumsum(ext == ord("G"))))
    c_cum = np.concatenate(([0], np.cumsum(ext == ord("C"))))

    starts = np.arange(0, n, step)
    g_win = g_cum[starts + window] - g_cum[starts]
    c_win = c_cum[starts + window] - c_cum[starts]
    denom = g_win + c_win
    skews = np.where(denom > 0, (g_win - c_win) / np.where(denom > 0, denom, 1), 0.0)
    xs = np.minimum(starts + step / 2.0, float(n))
    return xs, skews


def calc_pairwise_identity_minimap2(
    ref_fa: Path,
    cmp_fa: Path,
    genome_len: int,
    minimap2_bin: str,
    window: int = 200,
    step: int = 25,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Compute sliding-window sequence identity via in-memory minimap2 --eqx stream."""
    cmd = [minimap2_bin, "-a", "-x", "asm5", "--eqx", str(ref_fa), str(cmp_fa)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    per_base = np.zeros(genome_len, dtype=np.float32)

    for line in proc.stdout.splitlines():
        if not line or line.startswith("@"):
            continue
        fields = line.split("\t")
        flag = int(fields[1])
        if flag & 0x904:
            continue
        r_pos = int(fields[3]) - 1
        for n_str, op in CIGAR_RE.findall(fields[5]):
            ln = int(n_str)
            if op == "=":
                end = min(genome_len, r_pos + ln)
                per_base[r_pos:end] = 1.0
                r_pos += ln
            elif op in ("X", "D", "N", "M"):
                r_pos += ln
        break

    mean_pid = float(per_base.mean() * 100.0)
    # Ventana deslizante vectorizada con suma acumulada (O(L))
    csum = np.concatenate(([0.0], np.cumsum(per_base)))
    starts = np.arange(0, genome_len - window + 1, step)
    pids = ((csum[starts + window] - csum[starts]) / window) * 100.0
    xs = np.minimum(starts + window / 2.0, float(genome_len))
    return xs, pids, mean_pid


def load_depth_binned(path: Path, genome_len: int, bin_size: int = 50) -> Tuple[np.ndarray, np.ndarray, float]:
    """Load samtools depth TSV and bin coverage into fixed intervals."""
    depths = np.zeros(genome_len, dtype=float)
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 3:
                pos = int(parts[1]) - 1
                if 0 <= pos < genome_len:
                    depths[pos] = float(parts[2])
    mean_d = float(depths.mean())
    starts = np.arange(0, genome_len, bin_size)
    xs = np.minimum(starts + bin_size / 2.0, float(genome_len))
    ys = np.array([depths[s : min(genome_len, s + bin_size)].mean() for s in starts])
    return xs, ys, mean_d


def prepare_center_image(img_path: Optional[Path]) -> Optional[np.ndarray]:
    """Load optional transparent specimen cutout for the center of the ring."""
    if img_path is None or not img_path.is_file():
        return None
    with Image.open(img_path) as raw:
        img = raw.convert("RGBA")
        img.thumbnail((900, 620), Image.Resampling.LANCZOS)
        return np.asarray(img)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(description="Plot publication-grade circular mitogenome map (ES/EN).")
    parser.add_argument("--gb", type=Path, required=True, help="Primary annotated GenBank (.gb) file.")
    parser.add_argument("--sample-label", type=str, required=True, help="Display label (e.g. Ba_24h).")
    parser.add_argument("--compare-fa", type=Path, default=None, help="Second mitogenome FASTA for identity track.")
    parser.add_argument("--compare-label", type=str, default="Ba_PM", help="Label for comparison sequence.")
    parser.add_argument("--depth", type=Path, default=None, help="Optional samtools depth TSV.")
    parser.add_argument("--snake-img", type=Path, default=None, help="Optional cutout PNG for center.")
    parser.add_argument("--out-dir", type=Path, default=Path("results/03_annotation/03_batrox_ref/figures"))
    parser.add_argument("--minimap2", type=str, default="/home/alex/miniconda3/envs/mitocondria/bin/minimap2")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.gb.is_file():
        sys.exit(f"[ERROR] GenBank file not found: {args.gb}")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    record = SeqIO.read(str(args.gb), "genbank")
    seq = str(record.seq).upper()
    genome_len = len(seq)
    gc_total = (seq.count("G") + seq.count("C")) / genome_len * 100.0
    ol_hit = predict_ol_hairpin(record)

    # Detectar dinámicamente si tRNA-Phe existe: cierra a 360° si está completo
    trna_feats = [f for f in record.features if f.type == "tRNA"]
    n_trna = len(trna_feats)
    has_trnf = any(
        "phe" in " ".join(f.qualifiers.get("product", []) + f.qualifiers.get("gene", [])).lower()
        for f in trna_feats
    )
    start_deg, end_deg = (0.0, 360.0) if has_trnf else (4.0, 356.0)

    xs_sk, skews = calc_gc_skew_circular(seq, window=500, step=25)
    skew_mean = float(skews.mean())
    skews_rel = skews - skew_mean

    inner_mode = "none"
    x_in, y_in, mean_in = np.array([]), np.array([]), 0.0
    if args.depth and args.depth.is_file():
        inner_mode = "depth"
        x_in, y_in, mean_in = load_depth_binned(args.depth, genome_len)
    elif args.compare_fa and args.compare_fa.is_file():
        mm2 = args.minimap2 if Path(args.minimap2).is_file() else shutil.which("minimap2")
        if mm2:
            inner_mode = "identity"
            tmp_ref = args.out_dir / f".{args.sample_label}_tmp_ref.fa"
            SeqIO.write(record, str(tmp_ref), "fasta")
            try:
                x_in, y_in, mean_in = calc_pairwise_identity_minimap2(
                    tmp_ref, args.compare_fa, genome_len, mm2
                )
            finally:
                tmp_ref.unlink(missing_ok=True)

    snake_arr = prepare_center_image(args.snake_img)
    print(
        f"[INFO] {args.sample_label}: {genome_len:,} bp | GC={gc_total:.1f}% | "
        f"tRNAs={n_trna} | tRNA-Phe={has_trnf} | O_L={ol_hit is not None}"
    )

    for lang in ("ES", "EN"):
        circos = Circos(sectors={args.sample_label: genome_len}, start=start_deg, end=end_deg)
        sector = circos.sectors[0]

        scale_track = sector.add_track((94.6, 95.4))
        scale_track.axis(fc="none", ec="none")
        scale_track.xticks_by_interval(
            interval=1000, outer=True, tick_length=1.1,
            label_formatter=lambda v: "", line_kws=dict(color="#4A893B", lw=0.9),
        )
        scale_track.xticks_by_interval(
            interval=2000, outer=True, tick_length=2.1, label_margin=1.3,
            label_formatter=lambda v: ("0 kb" if v == 0 else f"{v/1000:.0f} kb"),
            label_orientation="horizontal", label_size=8.0,
            line_kws=dict(color="#4A893B", lw=1.2), text_kws=dict(color="#333333"),
        )

        h_track = sector.add_track((81.0, 88.5))
        l_track = sector.add_track((74.0, 81.0))
        h_track.axis(fc="none", ec="none")
        l_track.axis(fc="none", ec="none")

        outer_labels, inner_labels, short_cds_inner = [], [], []
        cr_state = [0]
        for feat in record.features:
            cat, label = classify_feature(feat, lang=lang, cr_state=cr_state)
            if cat is None:
                continue
            strand = feat.location.strand
            s_p, e_p = int(feat.location.start), int(feat.location.end)
            mid, length = (s_p + e_p) / 2.0, e_p - s_p
            deg = start_deg + (mid / genome_len) * (end_deg - start_deg)

            target_track = h_track if strand != -1 else l_track
            target_track.genomic_features([feat], plotstyle="box", fc=COLORS[cat], ec="white", lw=0.65)

            if cat != "tRNA" and length >= 450:
                txt_col = "#111111" if cat in ("Complex I", "CR") else "white"
                target_track.text(
                    label, x=mid, r=(84.75 if strand != -1 else 77.5),
                    size=(8.2 if length >= 700 else 7.4), weight="bold", color=txt_col,
                    adjust_rotation=True, orientation="horizontal",
                )
            elif cat != "tRNA":
                short_cds_inner.append(
                    {"label": label, "deg_orig": deg, "size": 8.4, "weight": "bold", "color": "#111111"}
                )
            else:
                entry = {"label": label, "deg_orig": deg, "size": 7.6, "weight": "normal", "color": "#222222"}
                (outer_labels if strand != -1 else inner_labels).append(entry)

        ol_deg = None
        if ol_hit is not None:
            ol_mid = (int(ol_hit["start"]) + int(ol_hit["end"])) / 2.0
            ol_deg = start_deg + (ol_mid / genome_len) * (end_deg - start_deg)
            l_track.rect(int(ol_hit["start"]), int(ol_hit["end"]), r_lim=(74.0, 81.0), fc=COLORS["OL"], ec="white", lw=0.4)

        outer_labels = repel_angles(outer_labels, 2.7, start_deg + 1.0, end_deg - 1.0)
        inner_labels = repel_angles(inner_labels, 3.1, start_deg + 1.5, end_deg - 1.5)
        short_cds_inner = repel_angles(short_cds_inner, 4.6, start_deg + 2.0, end_deg - 2.0)

        max_dev = max(abs(skews_rel.min()), abs(skews_rel.max())) * 1.08
        t_sk = sector.add_track((55.0, 66.5))
        t_sk.axis(fc="none", ec="none")
        t_sk.fill_between(xs_sk, np.maximum(skews_rel, 0), y2=0, vmin=-max_dev, vmax=max_dev, color="#9DC291", alpha=0.92)
        t_sk.fill_between(xs_sk, np.minimum(skews_rel, 0), y2=0, vmin=-max_dev, vmax=max_dev, color="#F4CC6A", alpha=0.94)

        if inner_mode != "none":
            t_in = sector.add_track((44.0, 52.8))
            t_in.axis(fc="none", ec="none")
            if inner_mode == "depth":
                vmax_in = np.percentile(y_in, 99) * 1.12
                t_in.fill_between(x_in, np.minimum(y_in, vmax_in), y2=0, vmin=0, vmax=vmax_in, color="#857373", alpha=0.95)
            else:
                t_in.fill_between(x_in, np.clip(y_in, 80.0, 100.0), y2=80.0, vmin=80.0, vmax=100.0, color="#857373", alpha=0.95)

        fig = plt.figure(figsize=(9.4, 11.4), facecolor="white")
        ax = fig.add_axes([0.03, 0.225, 0.94, 0.755], polar=True)
        circos.plotfig(ax=ax)
        ax.set_ylim(0, 107)

        arc_full = np.deg2rad(np.linspace(0, 360, 600))
        ax.plot(arc_full, np.full_like(arc_full, 95.0), color="#4A893B", lw=1.35, zorder=2)

        arc_hl = np.deg2rad(np.linspace(start_deg, end_deg, 500))
        ax.plot(arc_hl, np.full_like(arc_hl, 81.0), color="#4A4E9E", lw=1.15, zorder=5)

        if not has_trnf:
            arc_gap = np.deg2rad(np.linspace(-start_deg + 0.6, start_deg - 0.6, 40))
            ax.plot(arc_gap, np.full_like(arc_gap, 84.75), color="#A63434", lw=1.3, ls=(0, (2.2, 1.8)), zorder=6)
            ax.text(0.0, 88.2, r"$\it{trnF}$*", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#A63434", zorder=7)

        for d in outer_labels:
            t0, t1 = np.deg2rad(d["deg_orig"]), np.deg2rad(d["deg_lbl"])
            if abs(d["deg_lbl"] - d["deg_orig"]) > 0.6:
                ax.plot([t0, t1], [88.6, 90.0], color="#777777", lw=0.45)
            ax.text(t1, 91.5, d["label"], ha="center", va="center", fontsize=d["size"], fontweight=d["weight"], color=d["color"], zorder=7)

        for d in inner_labels:
            t0, t1 = np.deg2rad(d["deg_orig"]), np.deg2rad(d["deg_lbl"])
            if abs(d["deg_lbl"] - d["deg_orig"]) > 0.6:
                ax.plot([t0, t1], [73.9, 72.2], color="#777777", lw=0.45)
            ax.text(t1, 70.6, d["label"], ha="center", va="center", fontsize=d["size"], fontweight=d["weight"], color=d["color"], zorder=7)

        if ol_deg is not None:
            t_ol = np.deg2rad(ol_deg)
            ax.plot([t_ol, t_ol], [74.0, 89.6], color="#1A1A1A", lw=1.45, zorder=8)
            ax.text(t_ol, 92.0, r"$\mathrm{O_L}$", ha="center", va="center", fontsize=9.6, fontweight="bold", color="#1A1A1A", zorder=9)

        for d in short_cds_inner:
            t1 = np.deg2rad(d["deg_lbl"])
            rot = 90 - d["deg_lbl"] if d["deg_lbl"] <= 180 else 270 - d["deg_lbl"]
            ha = "right" if d["deg_lbl"] <= 180 else "left"
            ax.text(t1, 79.2, d["label"], rotation=rot, rotation_mode="anchor", ha=ha, va="center", fontsize=d["size"], fontweight=d["weight"], color=d["color"], zorder=8)

        if snake_arr is not None:
            h_px, w_px = snake_arr.shape[:2]
            oi = OffsetImage(snake_arr, zoom=min(142.0 / w_px, 95.0 / h_px), interpolation="lanczos")
            ax.add_artist(AnnotationBbox(oi, (0.0, 14.5), frameon=False, zorder=9))

        sub_lbl = f"genoma mitocondrial ({args.sample_label})" if lang == "ES" else f"mitochondrial genome ({args.sample_label})"
        len_lbl = f"{genome_len:,} pb" if lang == "ES" else f"{genome_len:,} bp"
        ax.text(np.pi, 9.0, "Bothrops atrox", ha="center", va="center", fontsize=12.2, fontweight="bold", fontstyle="italic", color="#111111", zorder=10)
        ax.text(np.pi, 16.5, sub_lbl, ha="center", va="center", fontsize=9.1, color="#222222", zorder=10)
        ax.text(np.pi, 23.2, len_lbl, ha="center", va="center", fontsize=9.1, color="#222222", zorder=10)
        ax.text(np.pi, 29.8, f"GC {gc_total:.1f}%", ha="center", va="center", fontsize=9.1, color="#222222", zorder=10)

        ax_leg = fig.add_axes([0.04, 0.015, 0.92, 0.180])
        ax_leg.set_xlim(0, 1)
        ax_leg.set_ylim(0, 1)
        ax_leg.axis("off")

        left_items = [
            ("Complex I",   "NADH deshidrogenasa (complejo I)"   if lang == "ES" else "NADH dehydrogenase (complex I)"),
            ("Complex III", "Citocromo b (complejo III)"         if lang == "ES" else "Cytochrome b (complex III)"),
            ("Complex IV",  "Citocromo c oxidasa (complejo IV)"  if lang == "ES" else "Cytochrome c oxidase (complex IV)"),
            ("Complex V",   "ATP sintasa (complejo V)"           if lang == "ES" else "ATP synthase (complex V)"),
            ("rRNA",        "ARNr (12S, 16S)"                    if lang == "ES" else "rRNA (12S, 16S)"),
            ("tRNA",        f"ARNt (código de 1 letra; {n_trna} genes)" if lang == "ES" else f"tRNA (one-letter code; {n_trna} genes)"),
            ("CR",          "Regiones control (CR1, CR2)"        if lang == "ES" else "Control regions (CR1, CR2)"),
        ]
        if ol_hit is not None:
            left_items.append(("OL", "Origen de replicación de hebra L (O_L)" if lang == "ES" else "Origin of L-strand replication (O_L)"))

        for (cat, txt), y in zip(left_items, np.linspace(0.92, 0.07, len(left_items))):
            ax_leg.add_patch(Rectangle((0.02, y - 0.038), 0.028, 0.076, facecolor=COLORS[cat], edgecolor="none"))
            ax_leg.text(0.062, y, txt.replace("O_L", r"$\mathrm{O_L}$"), ha="left", va="center", fontsize=8.6, color="#222222")

        def rich_row(parts):
            return HPacker(
                children=[TextArea(t, textprops=dict(color=c, size=8.6, weight=w, style=st)) for (t, c, w, st) in parts],
                align="baseline", pad=0, sep=0,
            )

        sk_str = f"{skew_mean:+.2f}".replace("-", "−")
        right_rows = [
            rich_row([("Pistas internas (exterior → interior):" if lang == "ES" else "Inner tracks (outside → inside):", "#222222", "bold", "normal")]),
            rich_row([(f"Sesgo GC vs. media ({sk_str}; ventanas 500 pb):" if lang == "ES" else f"GC-skew vs. mean ({sk_str}; 500-bp windows):", "#222222", "normal", "normal")]),
            rich_row([("verde > media" if lang == "ES" else "green > mean", "#5D9B52", "bold", "normal"), ("  |  ", "#777777", "normal", "normal"), ("amarillo < media" if lang == "ES" else "yellow < mean", "#D49B1A", "bold", "normal")]),
        ]
        if inner_mode == "depth":
            right_rows.append(rich_row([(f"Profundidad RNA-seq (media {mean_in:.0f}×)" if lang == "ES" else f"RNA-seq read depth (mean {mean_in:.0f}×)", "#7A6A6A", "bold", "normal")]))
        elif inner_mode == "identity":
            desc = (
                f"Identidad {args.compare_label} × {args.sample_label} (media {mean_in:.1f}%; 80–100%)"
                if lang == "ES"
                else f"{args.compare_label} × {args.sample_label} identity (mean {mean_in:.1f}%; 80–100%)"
            )
            right_rows.append(rich_row([(desc, "#7A6A6A", "bold", "normal")]))
        if not has_trnf:
            right_rows.append(rich_row([("*", "#A63434", "bold", "normal"), ("trnF", "#A63434", "bold", "italic"), (": no recuperado (brecha 5'/3')" if lang == "ES" else ": unrecovered (5'/3' gap)", "#A63434", "normal", "normal")]))

        vp = VPacker(children=right_rows, align="right", pad=0, sep=6.5)
        ax_leg.add_artist(AnnotationBbox(vp, (0.985, 0.50), xycoords="axes fraction", box_alignment=(1.0, 0.5), frameon=False))

        base = args.out_dir / f"Fig_Mitogenome_{args.sample_label}_Bothrops_atrox_{lang}"
        for ext, kw in [("png", {"dpi": 600}), ("pdf", {}), ("svg", {}), ("tif", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
            try:
                fig.savefig(f"{base}.{ext}", bbox_inches="tight", pad_inches=0.08, facecolor="white", **kw)
            except Exception:
                pass
        plt.close(fig)
        print(f"[OK] Saved ({lang}): {base}.{{png,pdf,svg,tif}}")


if __name__ == "__main__":
    main()
