#!/usr/bin/env python3
import re, subprocess, tempfile
from pathlib import Path

OUT = Path("results/comparative_16mito")
(OUT / "genes").mkdir(parents=True, exist_ok=True)
(OUT / "alignments").mkdir(parents=True, exist_ok=True)

TAXA = [
    ("B_atrox_SRR31297167",      "results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb"),
    ("B_atrox_Ba_24h",           "results/03_annotation/02_final_polished/Ba_24h_mito_clean.gb"),
    ("B_atrox_Ba_PM",            "results/03_annotation/02_final_polished/Ba_PM_mito_clean.gb"),
    ("B_atrox_SRR13153638",      "results/03_annotation/02_final_polished/SRR13153638_mito_clean.gb"),
    ("B_atrox_SRR1953003",       "results/03_annotation/02_final_polished/SRR1953003_mito_clean.gb"),
    ("Bothrops_sp_SRR19582219",  "results/03_annotation/02_final_polished/SRR19582219_mito_clean.gb"),
    ("B_atrox_SRR26825355",      "results/03_annotation/02_final_polished/SRR26825355_mito_clean.gb"),
    ("Bothrops_jararaca",        "data/ref/Bjararaca_mitogenome_ref.gb"),
    ("Bothrops_insularis",       "data/comparative_mitogenomes/gb/Bothrops_insularis_PX647012.1.gb"),
    ("Bothrops_diporus",         "data/comparative_mitogenomes/gb/Bothrops_diporus_NC_039649.1.gb"),
    ("Bothrops_pubescens",       "data/comparative_mitogenomes/gb/Bothrops_pubescens_NC_039648.1.gb"),
    ("Bothrops_pictus",          "data/comparative_mitogenomes/gb/Bothrops_pictus_CM177830.1_annotated.gb"),
    ("Crotalus_adamanteus",      "data/comparative_mitogenomes/gb/Crotalus_adamanteus_NC_041524.1.gb"),
    ("Crotalus_horridus",        "data/comparative_mitogenomes/gb/Crotalus_horridus_HM641837.1.gb"),
    ("Lachesis_muta",            "data/comparative_mitogenomes/gb/Lachesis_muta_NC_081003.1.gb"),
    ("Boa_constrictor",          "data/comparative_mitogenomes/gb/Boa_constrictor_NC_007398.1.gb"),
]

PCGS  = ["ND1","ND2","COX1","COX2","ATP8","ATP6","COX3","ND3","ND4L","ND4","ND5","ND6","CYTB"]
RRNAS = ["12S","16S"]
ALIAS = {"NAD1":"ND1","NAD2":"ND2","COX1":"COX1","CO1":"COX1","COI":"COX1","COX2":"COX2","CO2":"COX2","COII":"COX2",
         "ATP8":"ATP8","ATP6":"ATP6","COX3":"COX3","CO3":"COX3","COIII":"COX3","NAD3":"ND3","NAD4L":"ND4L",
         "NAD4":"ND4","NAD5":"ND5","NAD6":"ND6","COB":"CYTB","CYB":"CYTB","CYTB":"CYTB"}
T2 = {'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
      'TGT':'C','TGC':'C','TGA':'W','TGG':'W','CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
      'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R','ATT':'I','ATC':'I','ATA':'M','ATG':'M',
      'ACT':'T','ACC':'T','ACA':'T','ACG':'T','AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'*','AGG':'*',
      'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
      'GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def parse_gb(path):
    txt = Path(path).read_text(encoding="utf-8")
    seq = "".join(c for c in txt.split("ORIGIN", 1)[1] if c.isalpha()).upper()
    out = {}
    for ftype in ("CDS", "rRNA"):
        for blk in re.findall(rf'     {ftype}\s+.*?(?=\n     \S|\nORIGIN)', txt, re.S):
            loc_str = blk.splitlines()[0]
            coords = re.findall(r'(\d+)\.\.>?(\d+)', loc_str)
            sub = "".join(seq[int(a)-1:int(b)] for a, b in coords)
            if "complement(" in loc_str:
                sub = rc(sub)
            if ftype == "CDS":
                raw = (m.group(1) if (m := re.search(r'/gene="([^"]+)"', blk)) else "").upper()
                g = ALIAS.get(raw, raw)
                if g in PCGS: out[g] = sub
            else:
                prod = (m.group(1) if (m := re.search(r'/(?:product|gene)="([^"]+)"', blk)) else "").lower()
                if any(k in prod for k in ("12s", "s-rrna", "small", "rrns")): out["12S"] = sub
                elif any(k in prod for k in ("16s", "l-rrna", "large", "rrnl")): out["16S"] = sub
    return out

def run_mafft(seqs_dict):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for k, v in seqs_dict.items(): tf.write(f">{k}\n{v}\n")
        tmp = tf.name
    res = subprocess.run(["mafft", "--auto", "--quiet", "--thread", "8", tmp], capture_output=True, text=True, check=True).stdout
    Path(tmp).unlink(missing_ok=True)
    aln, cur = {}, None
    for l in res.splitlines():
        if l.startswith(">"): cur = l[1:].strip(); aln[cur] = []
        else: aln[cur].append(l.strip().upper())
    return {k: "".join(v) for k, v in aln.items()}

data = {name: parse_gb(p) for name, p in TAXA}
names = [n for n, _ in TAXA]

# 1. Auditoria de completitud y paradas internas
print("=== AUDITORIA 16 MITOGENOMAS (13 PCGs + 2 rRNAs) ===")
for n in names:
    miss = [g for g in PCGS + RRNAS if g not in data[n]]
    assert not miss, f"Faltan genes en {n}: {miss}"
print(f"[OK] 16/16 taxones poseen los 13 PCGs + 2 rRNAs (240 secuencias extraidas).")

# 2. Alineamiento guiado por codones para los 13 PCGs
cat_nt = {n: [] for n in names}
cat_aa = {n: [] for n in names}
parts_nt, parts_aa = [], []
pos_nt = pos_aa = 1

for g in PCGS:
    nt_trim, aa_in = {}, {}
    for n in names:
        s = data[n][g]
        s = s[:(len(s)//3)*3]
        if len(s) >= 3 and T2.get(s[-3:], "") == "*":
            s = s[:-3]
        aa = "".join(T2.get(s[i:i+3], "X") for i in range(0, len(s), 3))
        if "*" in aa:
            print(f"  [WARN] Parada interna en {n} / {g}: {aa.count('*')} (enmascarada como X)")
        nt_trim[n] = s
        aa_in[n] = aa.replace("*", "X")
    aa_aln = run_mafft(aa_in)
    nt_aln = {}
    for n in names:
        buf, idx = [], 0
        for ch in aa_aln[n]:
            if ch == "-": buf.append("---")
            else: buf.append(nt_trim[n][idx:idx+3]); idx += 3
        nt_aln[n] = "".join(buf)
    L_nt, L_aa = len(next(iter(nt_aln.values()))), len(next(iter(aa_aln.values())))
    with open(OUT / "alignments" / f"{g}_codon_aln.fa", "w") as f:
        for n in names: f.write(f">{n}\n{nt_aln[n]}\n")
    for n in names:
        cat_nt[n].append(nt_aln[n]); cat_aa[n].append(aa_aln[n])
    parts_nt.append((g, pos_nt, pos_nt + L_nt - 1))
    parts_aa.append((g, pos_aa, pos_aa + L_aa - 1))
    pos_nt += L_nt; pos_aa += L_aa

# 3. Alineamiento + ClipKIT (smart-gap) para 12S y 16S
cat_all = {n: list(cat_nt[n]) for n in names}
parts_all = list(parts_nt)
pos_all = pos_nt
for r in RRNAS:
    raw_aln = run_mafft({n: data[n][r] for n in names})
    raw_p = OUT / "alignments" / f"{r}_raw_aln.fa"
    trim_p = OUT / "alignments" / f"{r}_clipkit.fa"
    with open(raw_p, "w") as f:
        for n in names: f.write(f">{n}\n{raw_aln[n]}\n")
    subprocess.run(["clipkit", str(raw_p), "-m", "smart-gap", "-o", str(trim_p)],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    tr, cur = {}, None
    for l in open(trim_p):
        if l.startswith(">"): cur = l[1:].strip(); tr[cur] = []
        else: tr[cur].append(l.strip().upper())
    tr = {k: "".join(v) for k, v in tr.items()}
    L_r = len(next(iter(tr.values())))
    for n in names: cat_all[n].append(tr[n])
    parts_all.append((r, pos_all, pos_all + L_r - 1))
    pos_all += L_r

# 4. Escribir supermatrices y particiones NEXUS para IQ-TREE
def write_fa(path, d):
    with open(path, "w") as f:
        for n in names: f.write(f">{n}\n{''.join(d[n])}\n")

write_fa(OUT / "16mito_13PCGs_nt.fa", cat_nt)
write_fa(OUT / "16mito_13PCGs_aa.fa", cat_aa)
write_fa(OUT / "16mito_13PCGs_2rRNAs.fa", cat_all)

with open(OUT / "16mito_13PCGs_2rRNAs.partitions.nex", "w") as f:
    f.write("#nexus\nbegin sets;\n")
    for g, s, e in parts_all:
        if g in PCGS:
            f.write(f"  charset {g}_pos1 = {s}-{e}\\3;\n")
            f.write(f"  charset {g}_pos2 = {s+1}-{e}\\3;\n")
            f.write(f"  charset {g}_pos3 = {s+2}-{e}\\3;\n")
        else:
            f.write(f"  charset rRNA_{g} = {s}-{e};\n")
    f.write("end;\n")

with open(OUT / "16mito_13PCGs_aa.partitions.nex", "w") as f:
    f.write("#nexus\nbegin sets;\n")
    for g, s, e in parts_aa:
        f.write(f"  charset {g}_aa = {s}-{e};\n")
    f.write("end;\n")

print(f"[OK] Supermatriz 13 PCGs nt: {pos_nt-1:,} bp | 13 PCGs aa: {pos_aa-1:,} aa | 13 PCGs + 2 rRNAs: {pos_all-1:,} bp")
