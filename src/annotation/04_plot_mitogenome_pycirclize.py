import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["mathtext.fontset"] = "dejavusans"

import os
import subprocess
import tempfile
import numpy as np
from Bio import SeqIO
from matplotlib.patches import Patch
from pycirclize import Circos

# --- 1. Configuración ---
GB_BA24 = "Ba2_mito_clean.gb"
FA_BAPM = "Ba1_mito_clean.fa"
DEPTH_BA24 = "Ba2_depth.tsv"   # Opcional (Nivel 2)
DEPTH_BAPM = "Ba1_depth.tsv"   # Opcional (Nivel 2)
OUT_PREFIX = "Mapa_Mitogenoma_Ba_24h_pyCirclize_v2"

# Elige "mitos" (nad1, cox1, cob, rrnS) o "genbank" (ND1, COX1, CYTB, 12S)
NAMING = "mitos"

START_DEG = 10   # Apertura de 20° en las 12 en punto
END_DEG = 350

COLORS = {
    "Complex I":   "#3B6EB5",
    "Complex III": "#FDE08D",
    "Complex IV":  "#D73027",
    "Complex V":   "#6BAED6",
    "rRNA":        "#B8B8B8",
    "tRNA":        "#333333",
    "CR":          "#7570B3",
}

MITOS_MAP = {
    "ND1": "nad1", "ND2": "nad2", "ND3": "nad3", "ND4": "nad4",
    "ND4L": "nad4L", "ND5": "nad5", "ND6": "nad6",
    "COX1": "cox1", "COX2": "cox2", "COX3": "cox3",
    "ATP6": "atp6", "ATP8": "atp8", "CYTB": "cob",
    "12S": "rrnS", "16S": "rrnL",
}

TRNA_1LETTER = {
    "Phe": "F", "Val": "V", "Leu": "L", "Ile": "I", "Gln": "Q",
    "Met": "M", "Trp": "W", "Ala": "A", "Asn": "N", "Cys": "C",
    "Tyr": "Y", "Ser": "S", "Asp": "D", "Lys": "K", "Gly": "G",
    "Arg": "R", "His": "H", "Glu": "E", "Thr": "T", "Pro": "P",
}

def fmt_name(name):
    return MITOS_MAP.get(name, name) if NAMING == "mitos" else name

def classify_feature(feat):
    ftype = feat.type
    mid = (int(feat.location.start) + int(feat.location.end)) / 2.0
    strand = feat.location.strand

    if ftype == "CDS":
        gene = feat.qualifiers.get("gene", [""])[0].upper()
        lbl = fmt_name(gene)
        if gene.startswith("ND"):
            return "Complex I", lbl
        if gene in ("CYTB", "COB"):
            return "Complex III", lbl
        if gene.startswith("COX"):
            return "Complex IV", lbl
        if gene.startswith("ATP"):
            return "Complex V", lbl
    elif ftype == "rRNA":
        prod = feat.qualifiers.get("product", [""])[0]
        base = "12S" if "12S" in prod else ("16S" if "16S" in prod else prod)
        return "rRNA", fmt_name(base)
    elif ftype == "tRNA":
        prod = feat.qualifiers.get("product", [""])[0]
        aa = prod.replace("tRNA-", "")[:3]
        code = TRNA_1LETTER.get(aa, aa)
        if code == "L":
            code = "L2" if mid < 7000 else "L1"
        elif code == "S":
            code = "S2" if strand == -1 else "S1"
        return "tRNA", code
    elif ftype == "D-loop":
        note = feat.qualifiers.get("note", [""])[0]
        label = "CR1" if "1" in note else ("CR2" if "2" in note else "CR")
        return "CR", label
    return None, None

def pos_to_deg(pos, genome_len):
    return START_DEG + (pos / genome_len) * (END_DEG - START_DEG)

def repel_angles(items, min_gap=4.2, low=START_DEG + 1.5, high=END_DEG - 1.5):
    if not items:
        return []
    items = sorted(items, key=lambda d: d["deg_orig"])
    degs = [d["deg_orig"] for d in items]
    for _ in range(150):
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
    for d, new_deg in zip(items, degs):
        d["deg_lbl"] = new_deg
    return items

def calc_gc_tracks(seq, window=200, step=20):
    xs, gcs, skews = [], [], []
    for start in range(0, len(seq) - window + 1, step):
        sub = seq[start:start + window]
        g, c = sub.count("G"), sub.count("C")
        xs.append(start + window / 2.0)
        gcs.append((g + c) / window * 100.0)
        skews.append((g - c) / (g + c) if (g + c) > 0 else 0.0)
    return np.array(xs), np.array(gcs), np.array(skews)

def calc_bapm_identity_on_ba24(seq_ba24, fa_bapm, window=150, step=25):
    rec_pm = SeqIO.read(fa_bapm, "fasta")
    seq_pm = str(rec_pm.seq).upper()
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write(f">Ba_24h\n{seq_ba24}\n>Ba_PM\n{seq_pm}\n")
        tmp_fa = tf.name
    out = subprocess.run(["mafft", "--retree", "2", "--quiet", tmp_fa],
                         capture_output=True, text=True, check=True).stdout
    os.remove(tmp_fa)
    aln, cur = {}, None
    for line in out.splitlines():
        if line.startswith(">"):
            cur = line[1:].strip()
            aln[cur] = []
        else:
            aln[cur].append(line.strip().upper())
    a24, apm = "".join(aln["Ba_24h"]), "".join(aln["Ba_PM"])
    per_base = np.array([1.0 if (bpm == b24) else 0.0 for b24, bpm in zip(a24, apm) if b24 != "-"])
    xs, pids = [], []
    for start in range(0, len(per_base) - window + 1, step):
        xs.append(start + window / 2.0)
        pids.append(per_base[start:start + window].mean() * 100.0)
    return np.array(xs), np.array(pids)

def load_depth_binned(path, genome_len, bin_size=50):
    depths = np.zeros(genome_len, dtype=float)
    with open(path) as f:
        for line in f:
            parts = line.split()
            pos = int(parts[1]) - 1
            if 0 <= pos < genome_len:
                depths[pos] = float(parts[2])
    xs, ys = [], []
    for start in range(0, genome_len, bin_size):
        end = min(genome_len, start + bin_size)
        xs.append((start + end) / 2.0)
        ys.append(np.log10(depths[start:end].mean() + 1.0))
    return np.array(xs), np.array(ys)

# --- 2. Cargar datos ---
record = SeqIO.read(GB_BA24, "genbank")
seq_ba24 = str(record.seq).upper()
genome_len = len(seq_ba24)
has_depth = os.path.exists(DEPTH_BA24) and os.path.exists(DEPTH_BAPM)

circos = Circos(sectors={"Ba_24h": genome_len}, start=START_DEG, end=END_DEG)
sector = circos.sectors[0]

# --- 3. Anillos de genes (Hebra H: 83–91, Hebra L: 74–82) ---
h_track = sector.add_track((83, 91))
l_track = sector.add_track((74, 82))
h_track.axis(fc="none", ec="#E0E0E0", lw=0.4)
l_track.axis(fc="none", ec="#E0E0E0", lw=0.4)

outer_labels = []
inner_labels = []

for feat in record.features:
    cat, label = classify_feature(feat)
    if cat is None:
        continue
    strand = feat.location.strand
    color = COLORS[cat]
    start_p, end_p = int(feat.location.start), int(feat.location.end)
    mid = (start_p + end_p) / 2.0
    length = end_p - start_p
    deg = pos_to_deg(mid, genome_len)

    target_track = h_track if strand == 1 else l_track
    pstyle = "box" if cat in ("CR", "tRNA") else "arrow"
    target_track.genomic_features([feat], plotstyle=pstyle, fc=color, ec="black", lw=0.45)

    is_gene = cat in ("Complex I", "Complex III", "Complex IV", "Complex V", "rRNA")
    fstyle = "italic" if (NAMING == "mitos" and is_gene) else "normal"

    if cat != "tRNA" and length >= 450:
        txt_color = "black" if cat in ("Complex III", "rRNA") else "white"
        target_track.text(
            label, x=mid, r=(87.0 if strand == 1 else 78.0),
            size=7.8, weight="bold", style=fstyle, color=txt_color,
            adjust_rotation=True, orientation="horizontal",
        )
    else:
        entry = {
            "label": label, "deg_orig": deg, "is_trna": (cat == "tRNA"),
            "style": fstyle, "weight": "normal" if cat == "tRNA" else "bold",
            "size": 7.0 if cat == "tRNA" else 7.3,
            "color": "#222222" if cat == "tRNA" else "#000000",
        }
        if strand == 1:
            outer_labels.append(entry)
        else:
            inner_labels.append(entry)

outer_labels = repel_angles(outer_labels, min_gap=4.3)
inner_labels = repel_angles(inner_labels, min_gap=5.2)

# --- 4. Regla de kb ---
scale_track = sector.add_track((61.5, 62.5))
scale_track.axis(fc="none", ec="none")
scale_track.xticks_by_interval(
    interval=2000,
    outer=False,
    tick_length=1.4,
    label_margin=1.1,
    label_formatter=lambda v: f"{v/1000:.0f} kb",
    label_orientation="horizontal",
    label_size=7.0,
    text_kws=dict(color="#444444"),
)

# --- 5. Anillos internos ---
xs_gc, gcs, skews = calc_gc_tracks(seq_ba24, window=200, step=20)
gc_mean = gcs.mean()

if has_depth:
    x_d24, y_d24 = load_depth_binned(DEPTH_BA24, genome_len)
    x_dpm, y_dpm = load_depth_binned(DEPTH_BAPM, genome_len)
    vmax_d = max(y_d24.max(), y_dpm.max()) * 1.05

    t_d24 = sector.add_track((49, 55))
    t_d24.axis(fc="#F7F8FA", ec="#CCCCCC", lw=0.4)
    t_d24.fill_between(x_d24, y_d24, y2=0, vmin=0, vmax=vmax_d, color="#1B9E77", alpha=0.8)

    t_dpm = sector.add_track((42, 48))
    t_dpm.axis(fc="#F7F8FA", ec="#CCCCCC", lw=0.4)
    t_dpm.fill_between(x_dpm, y_dpm, y2=0, vmin=0, vmax=vmax_d, color="#D95F02", alpha=0.8)

    gc_lim, skew_lim = (34.5, 40.5), (27, 33)
    track_tags = [("Ba_24h", 52), ("Ba_PM", 45), ("GC%", 37.5), ("Skew", 30)]
else:
    xs_id, pids = calc_bapm_identity_on_ba24(seq_ba24, FA_BAPM, window=150, step=25)
    t_pm = sector.add_track((48, 55))
    t_pm.axis(fc="#F7F8FA", ec="#CCCCCC", lw=0.4)
    t_pm.fill_between(xs_id, pids, y2=0, vmin=0, vmax=100, color="#1B9E77", alpha=0.8)

    gc_lim, skew_lim = (38.5, 46), (29, 36.5)
    track_tags = [("Ba_PM×24h", 51.5), ("GC%", 42.2), ("GC-skew", 32.7)]

t_gc = sector.add_track(gc_lim)
t_gc.axis(fc="none", ec="#CCCCCC", lw=0.4)
t_gc.fill_between(xs_gc, np.maximum(gcs, gc_mean), y2=gc_mean, vmin=20, vmax=65, color="#444444", alpha=0.85)
t_gc.fill_between(xs_gc, np.minimum(gcs, gc_mean), y2=gc_mean, vmin=20, vmax=65, color="#A6A6A6", alpha=0.65)

max_sk = max(abs(skews.min()), abs(skews.max())) * 1.05
t_sk = sector.add_track(skew_lim)
t_sk.axis(fc="none", ec="#CCCCCC", lw=0.4)
t_sk.fill_between(xs_gc, np.maximum(skews, 0), y2=0, vmin=-max_sk, vmax=max_sk, color="#2C7BB6", alpha=0.85)
t_sk.fill_between(xs_gc, np.minimum(skews, 0), y2=0, vmin=-max_sk, vmax=max_sk, color="#E66101", alpha=0.85)

# --- 6. Título central y etiquetas de la brecha ---
circos.text("Bothrops atrox", r=6.0, deg=0, size=11.0, weight="bold", style="italic", color="#111111")
circos.text("Ba_24h (17,129 bp)", r=0.0, deg=0, size=9.2, weight="bold", color="#222222")
circos.text("Mitogenome", r=6.2, deg=180, size=8.5, color="#444444")

gap_rrna = "rrnS" if NAMING == "mitos" else "12S"
circos.text(r"$\it{trnF}$" + "\n(unrecovered)", r=96.5, deg=0, size=7.4, color="#990000")
for tag, r_tag in track_tags:
    circos.text(tag, r=r_tag, deg=0, size=5.8, weight="bold", color="#444444")

# --- 7. Renderizado, líneas guía y arco discontinuo ---
fig = circos.plotfig(figsize=(9.2, 9.2))
ax = fig.axes[0]

arc_scale = np.deg2rad(np.linspace(START_DEG, END_DEG, 400))
ax.plot(arc_scale, np.full_like(arc_scale, 62.0), color="#555555", lw=0.7)

arc_gap = np.deg2rad(np.linspace(-START_DEG + 1.2, START_DEG - 1.2, 60))
ax.plot(arc_gap, np.full_like(arc_gap, 87.0), color="#990000", lw=1.1, ls=(0, (3, 2.5)), alpha=0.75)

for d in outer_labels:
    t0 = np.deg2rad(d["deg_orig"])
    t1 = np.deg2rad(d["deg_lbl"])
    ax.plot([t0, t1], [91.2, 95.0], color="#777777", lw=0.55, clip_on=False)
    rot = 90 - d["deg_lbl"] if d["deg_lbl"] <= 180 else 270 - d["deg_lbl"]
    ha = "left" if d["deg_lbl"] <= 180 else "right"
    ax.text(t1, 96.2, d["label"], rotation=rot, rotation_mode="anchor",
            ha=ha, va="center", fontsize=d["size"], fontweight=d["weight"],
            fontstyle=d["style"], color=d["color"], clip_on=False)

for d in inner_labels:
    t0 = np.deg2rad(d["deg_orig"])
    t1 = np.deg2rad(d["deg_lbl"])
    ax.plot([t0, t1], [73.8, 70.2], color="#777777", lw=0.55, clip_on=False)
    rot = 90 - d["deg_lbl"] if d["deg_lbl"] <= 180 else 270 - d["deg_lbl"]
    ha = "right" if d["deg_lbl"] <= 180 else "left"
    ax.text(t1, 69.0, d["label"], rotation=rot, rotation_mode="anchor",
            ha=ha, va="center", fontsize=d["size"], fontweight=d["weight"],
            fontstyle=d["style"], color=d["color"], clip_on=False)

# --- 8. Leyenda y exportación ---
lbl_c1 = r"Complex I ($\it{nad1}$–$\it{6}$, $\it{nad4L}$)" if NAMING == "mitos" else "Complex I (ND1–6, ND4L)"
lbl_c3 = r"Complex III ($\it{cob}$)" if NAMING == "mitos" else "Complex III (CYTB)"
lbl_c4 = r"Complex IV ($\it{cox1}$–$\it{3}$)" if NAMING == "mitos" else "Complex IV (COX1–3)"
lbl_c5 = r"Complex V ($\it{atp6}$, $\it{atp8}$)" if NAMING == "mitos" else "Complex V (ATP6, ATP8)"
lbl_rr = r"rRNA ($\it{rrnS}$, $\it{rrnL}$)" if NAMING == "mitos" else "rRNA (12S, 16S)"

handles = [
    Patch(facecolor=COLORS["Complex I"], edgecolor="black", lw=0.5, label=lbl_c1),
    Patch(facecolor=COLORS["Complex III"], edgecolor="black", lw=0.5, label=lbl_c3),
    Patch(facecolor=COLORS["Complex IV"], edgecolor="black", lw=0.5, label=lbl_c4),
    Patch(facecolor=COLORS["Complex V"], edgecolor="black", lw=0.5, label=lbl_c5),
    Patch(facecolor=COLORS["rRNA"], edgecolor="black", lw=0.5, label=lbl_rr),
    Patch(facecolor=COLORS["tRNA"], edgecolor="black", lw=0.5, label="tRNA (21 genes)"),
    Patch(facecolor=COLORS["CR"], edgecolor="black", lw=0.5, label="Control regions (CR1, CR2)"),
]
if has_depth:
    handles += [
        Patch(facecolor="#1B9E77", alpha=0.8, label="RNA-seq depth Ba_24h (log10)"),
        Patch(facecolor="#D95F02", alpha=0.8, label="RNA-seq depth Ba_PM (log10)"),
    ]
else:
    handles.append(Patch(facecolor="#1B9E77", alpha=0.8, label="Ba_PM × Ba_24h identity (%)"))
handles += [
    Patch(facecolor="#444444", alpha=0.85, label=f"GC% (> {gc_mean:.1f}%)"),
    Patch(facecolor="#A6A6A6", alpha=0.65, label=f"GC% (< {gc_mean:.1f}%)"),
    Patch(facecolor="#2C7BB6", alpha=0.85, label="GC-skew (+)"),
    Patch(facecolor="#E66101", alpha=0.85, label="GC-skew (−)"),
]

fig.legend(
    handles=handles,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.05),
    ncol=3,
    frameon=False,
    fontsize=8.0,
)

fig.savefig(f"{OUT_PREFIX}.svg", bbox_inches="tight")
fig.savefig(f"{OUT_PREFIX}.png", dpi=600, bbox_inches="tight")
print(f"Generado: {OUT_PREFIX}.svg y {OUT_PREFIX}.png")
