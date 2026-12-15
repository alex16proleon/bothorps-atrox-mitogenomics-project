#!/usr/bin/env python3
import itertools, math, re, subprocess, tempfile
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path("results/comparative_15mito/metrics")
OUT.mkdir(parents=True, exist_ok=True)
ALN_DIR = Path("results/comparative_15mito/alignments")

PCGS = ["ND1","ND2","COX1","COX2","ATP8","ATP6","COX3","ND3","ND4L","ND4","ND5","ND6","CYTB"]
RRNAS = ["12S","16S"]
BATROX_6 = [
    "B_atrox_SRR31297167", "B_atrox_Ba_24h", "B_atrox_Ba_PM",
    "B_atrox_SRR26825355", "B_atrox_SRR13153638", "B_atrox_SRR1953003"
]
BOTHROPS_6SP = [
    "B_atrox_SRR31297167", "Bothrops_jararaca", "Bothrops_insularis",
    "Bothrops_diporus", "Bothrops_pubescens", "Bothrops_pictus"
]
WGS_10 = [
    ("B_atrox_SRR31297167", "results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb"),
    ("Bothrops_jararaca",   "data/ref/Bjararaca_mitogenome_ref.gb"),
    ("Bothrops_insularis",  "data/comparative_mitogenomes/gb/Bothrops_insularis_PX647012.1.gb"),
    ("Bothrops_diporus",    "data/comparative_mitogenomes/gb/Bothrops_diporus_NC_039649.1.gb"),
    ("Bothrops_pubescens",  "data/comparative_mitogenomes/gb/Bothrops_pubescens_NC_039648.1.gb"),
    ("Bothrops_pictus",     "data/comparative_mitogenomes/gb/Bothrops_pictus_CM177830.1_annotated.gb"),
    ("Crotalus_adamanteus", "data/comparative_mitogenomes/gb/Crotalus_adamanteus_NC_041524.1.gb"),
    ("Crotalus_horridus",   "data/comparative_mitogenomes/gb/Crotalus_horridus_HM641837.1.gb"),
    ("Lachesis_muta",       "data/comparative_mitogenomes/gb/Lachesis_muta_NC_081003.1.gb"),
    ("Boa_constrictor",     "data/comparative_mitogenomes/gb/Boa_constrictor_NC_007398.1.gb"),
]

T2 = {'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
      'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'W','TGG':'W',
      'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
      'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
      'ATT':'I','ATC':'I','ATA':'M','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
      'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'*','AGG':'*',
      'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
      'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}

def read_fa(path):
    d, cur = {}, None
    for l in open(path):
        if l.startswith(">"): cur = l[1:].strip(); d[cur] = []
        else: d[cur].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}

def mafft_pair(s1, s2):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        tf.write(f">a\n{s1}\n>b\n{s2}\n"); tmp = tf.name
    out = subprocess.run(["mafft", "--auto", "--quiet", tmp], capture_output=True, text=True, check=True).stdout
    Path(tmp).unlink(missing_ok=True)
    seqs, cur = {"a": [], "b": []}, None
    for l in out.splitlines():
        if l.startswith(">"): cur = l[1:].strip()
        else: seqs[cur].append(l.strip().upper())
    return "".join(seqs["a"]), "".join(seqs["b"])

def pair_stats(s1, s2):
    a, b = mafft_pair(s1, s2)
    aln_sites = matches = indels = cur_run = max_run = 0
    for x, y in zip(a, b):
        if x in "ACGT" and y in "ACGT":
            aln_sites += 1
            if x == y:
                matches += 1; cur_run += 1
                if cur_run > max_run: max_run = cur_run
            else:
                cur_run = 0
        elif (x == "-") ^ (y == "-"):
            indels += 1; cur_run = 0
    core_pid = (matches / aln_sites * 100.0) if aln_sites else 0.0
    glob_pid = (matches / len(a) * 100.0) if a else 0.0
    return core_pid, glob_pid, aln_sites, indels, max_run

# =============================================================================
# MODULO A: EVOLUCION CONCERTADA DE CR1 vs CR2 (10 WGS)
# =============================================================================
crs = {}
rows_cr = []
for name, gb_path in WGS_10:
    txt = Path(gb_path).read_text(encoding="utf-8")
    seq = "".join(c for c in txt.split("ORIGIN", 1)[1] if c.isalpha()).upper()
    L = len(seq)
    ivs = []
    for ftype in ("CDS", "rRNA", "tRNA"):
        for blk in re.findall(rf'     {ftype}\s+.*?(?=\n     \S|\nORIGIN)', txt, re.S):
            nm = m.group(1) if (m := re.search(r'/(?:gene|product)="([^"]+)"', blk)) else ftype
            for a, b in re.findall(r'(\d+)\.\.>?(\d+)', blk.splitlines()[0]):
                ivs.append((int(a) - 1, int(b), nm))
    ivs.sort()
    merged = []
    for s, e, nm in ivs:
        if not merged or s > merged[-1][1]: merged.append([s, e, nm, nm])
        elif e > merged[-1][1]: merged[-1][1] = e; merged[-1][3] = nm
    cr1 = cr2 = ""
    fl1 = fl2 = ""
    for i, cur in enumerate(merged):
        nxt = merged[(i + 1) % len(merged)]
        wraps = (i + 1 == len(merged))
        sub = (seq[cur[1]:] + seq[:nxt[0]]) if wraps else seq[cur[1]:nxt[0]]
        if len(sub) < 800: continue
        rflank = nxt[2].lower()
        if "phe" in rflank or "trnf" in rflank:
            cr1, fl1 = sub, f"{cur[3]}..{nxt[2]}"
        elif "leu" in rflank or "trnl" in rflank:
            cr2, fl2 = sub, f"{cur[3]}..{nxt[2]}"
    crs[name] = (cr1, cr2)
    core_pid, glob_pid, aln_bp, indels, max_run = pair_stats(cr1, cr2)
    rows_cr.append((name, len(cr1), len(cr2), len(cr1)-len(cr2), core_pid, glob_pid, aln_bp, indels, max_run, fl1, fl2))

with open(OUT / "01_CR1_vs_CR2_concerted_evolution.tsv", "w") as f:
    f.write("Taxon\tCR1_bp\tCR2_bp\tDelta_CR1_CR2\tCore_pid_pct\tGlobal_pid_pct\tAligned_bp\tIndel_bp\tMaxExactBlock_bp\tCR1_flanks\tCR2_flanks\n")
    for r in rows_cr:
        f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.2f}\t{r[5]:.2f}\t{r[6]}\t{r[7]}\t{r[8]}\t{r[9]}\t{r[10]}\n")

# Comparacion ortologa inter-especifica CR1-CR1 dentro de Bothrops (6 especies)
ortho_pids = []
for s1, s2 in itertools.combinations(BOTHROPS_6SP, 2):
    cp, _, _, _, _ = pair_stats(crs[s1][0], crs[s2][0])
    ortho_pids.append((s1, s2, cp))

print("=== MODULO A: EVOLUCION CONCERTADA CR1 vs CR2 (10 WGS) ===")
print(f"{'Taxon':<20} {'CR1':>5} {'CR2':>5} {'Diff':>5} {'Core%':>7} {'Glob%':>7} {'Indel':>6} {'MaxExact':>9}")
for r in rows_cr:
    print(f"{r[0]:<20} {r[1]:>5} {r[2]:>5} {r[3]:>+5} {r[4]:>7.2f} {r[5]:>7.2f} {r[7]:>6} {r[8]:>9}")
mean_intra_cr = sum(r[4] for r in rows_cr if r[0] in BOTHROPS_6SP) / len(BOTHROPS_6SP)
mean_ortho_cr = sum(x[2] for x in ortho_pids) / len(ortho_pids)
print(f"-> Bothrops (6 spp): identidad media intrapara CR1-CR2 = {mean_intra_cr:.2f}% vs ortologa CR1-CR1 = {mean_ortho_cr:.2f}%")

# =============================================================================
# MODULO B: DIVERSIDAD NUCLEOTIDICA (pi) POR GEN Y VENTANA DESLIZANTE
# =============================================================================
def calc_pi_cols(seqs):
    tot = valid = seg = pis = 0.0
    for col in zip(*seqs):
        bases = [b for b in col if b in "ACGT"]
        m = len(bases)
        if m < 2: continue
        valid += 1
        cnts = Counter(bases)
        if len(cnts) > 1:
            seg += 1
            if sum(1 for v in cnts.values() if v >= 2) >= 2: pis += 1
            same = sum(c * (c - 1) for c in cnts.values())
            tot += 1.0 - (same / (m * (m - 1)))
    return (tot / valid if valid else 0.0), int(valid), int(seg), int(pis)

# Precomputar NG86 (tabla genetica 2) para Modulo C
SENSE = [c for c, a in T2.items() if a != "*"]
S_SITES, N_SITES, DIFF_CACHE = {}, {}, {}
for c in SENSE:
    s = sum(sum(1 for b in "ACGT" if b != c[i] and T2[c[:i]+b+c[i+1:]] == T2[c]) / 3.0 for i in range(3))
    S_SITES[c], N_SITES[c] = s, 3.0 - s
for c1 in SENSE:
    for c2 in SENSE:
        if c1 == c2: DIFF_CACHE[(c1, c2)] = (0.0, 0.0); continue
        diffs = [i for i in range(3) if c1[i] != c2[i]]
        if len(diffs) == 1:
            DIFF_CACHE[(c1, c2)] = (1.0, 0.0) if T2[c1] == T2[c2] else (0.0, 1.0)
        elif len(diffs) == 2:
            i, j = diffs; paths = []
            for p1, p2 in ((i, j), (j, i)):
                mid = list(c1); mid[p1] = c2[p1]; mid = "".join(mid)
                if T2[mid] == "*": continue
                sd = (T2[c1] == T2[mid]) + (T2[mid] == T2[c2])
                paths.append((sd, 2 - sd))
            if not paths: paths = [(0.0, 2.0)]
            DIFF_CACHE[(c1, c2)] = (sum(x[0] for x in paths)/len(paths), sum(x[1] for x in paths)/len(paths))
        else:
            paths = []
            for perm in itertools.permutations(diffs):
                m1 = list(c1); m1[perm[0]] = c2[perm[0]]; m1 = "".join(m1)
                m2 = list(m1); m2[perm[1]] = c2[perm[1]]; m2 = "".join(m2)
                if T2[m1] == "*" or T2[m2] == "*": continue
                sd = (T2[c1] == T2[m1]) + (T2[m1] == T2[m2]) + (T2[m2] == T2[c2])
                paths.append((sd, 3 - sd))
            if not paths: paths = [(0.0, 3.0)]
            DIFF_CACHE[(c1, c2)] = (sum(x[0] for x in paths)/len(paths), sum(x[1] for x in paths)/len(paths))

def jc69(p):
    if p <= 0.0: return 0.0
    return -0.75 * math.log(1.0 - (4.0/3.0) * p) if p < 0.75 else float("nan")

def ng86_group(aln_dict, taxa):
    dns, dss, ws, pns, pss = [], [], [], [], []
    sat = 0
    for t1, t2 in itertools.combinations(taxa, 2):
        s1, s2 = aln_dict[t1], aln_dict[t2]
        S = N = Sd = Nd = 0.0
        for i in range(0, min(len(s1), len(s2)) - 2, 3):
            c1, c2 = s1[i:i+3], s2[i:i+3]
            if c1 not in S_SITES or c2 not in S_SITES: continue
            S += 0.5 * (S_SITES[c1] + S_SITES[c2])
            N += 0.5 * (N_SITES[c1] + N_SITES[c2])
            sd, nd = DIFF_CACHE[(c1, c2)]
            Sd += sd; Nd += nd
        pS, pN = Sd / S, Nd / N
        pns.append(pN); pss.append(pS)
        dS, dN = jc69(pS), jc69(pN)
        if math.isnan(dS) or math.isnan(dN) or dS == 0:
            sat += 1
        else:
            dns.append(dN); dss.append(dS); ws.append(dN / dS)
    mean = lambda arr: (sum(arr) / len(arr)) if arr else float("nan")
    return mean(dns), mean(dss), mean(ws), mean(pns), mean(pss), sat

print("\n=== MODULO B & C: DIVERSIDAD (pi) Y SELECCION (dN/dS, Bothrops 6 spp) ===")
print(f"{'Gene':<5} {'Len':>5} | {'pi_Batrox6':>10} {'S_Bat':>5} | {'pi_Both6sp':>10} {'PIS_B6':>6} | {'dN':>7} {'dS':>7} {'dN/dS':>7} {'sat':>3}")
gene_rows = []
for g in PCGS + RRNAS:
    aln = read_fa(ALN_DIR / (f"{g}_codon_aln.fa" if g in PCGS else f"{g}_clipkit.fa"))
    L = len(next(iter(aln.values())))
    pi_ba, _, s_ba, pis_ba = calc_pi_cols([aln[t] for t in BATROX_6])
    pi_bo, _, s_bo, pis_bo = calc_pi_cols([aln[t] for t in BOTHROPS_6SP])
    if g in PCGS:
        dn, ds, w, pn, ps, sat = ng86_group(aln, BOTHROPS_6SP)
        print(f"{g:<5} {L:>5} | {pi_ba:>10.4f} {s_ba:>5} | {pi_bo:>10.4f} {pis_bo:>6} | {dn:>7.4f} {ds:>7.4f} {w:>7.4f} {sat:>3}")
        gene_rows.append((g, "PCG", L, pi_ba, s_ba, pis_ba, pi_bo, s_bo, pis_bo, dn, ds, w, pn, ps, sat))
    else:
        print(f"{g:<5} {L:>5} | {pi_ba:>10.4f} {s_ba:>5} | {pi_bo:>10.4f} {pis_bo:>6} | {'NA':>7} {'NA':>7} {'NA':>7} {'-':>3}")
        gene_rows.append((g, "rRNA", L, pi_ba, s_ba, pis_ba, pi_bo, s_bo, pis_bo, float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), 0))

with open(OUT / "02_per_gene_pi_and_dNdS.tsv", "w") as f:
    f.write("Gene\tType\tAln_bp\tpi_Batrox6\tSegSites_Batrox6\tPIS_Batrox6\tpi_Bothrops6sp\tSegSites_Bothrops6sp\tPIS_Bothrops6sp\tdN_Both6sp\tdS_Both6sp\tw_dNdS_Both6sp\tpN_Both6sp\tpS_Both6sp\tSatPairs\n")
    for r in gene_rows:
        fmt = lambda x: "NA" if isinstance(x, float) and math.isnan(x) else (f"{x:.6f}" if isinstance(x, float) else str(x))
        f.write("\t".join(fmt(x) for x in r) + "\n")

# Ventana deslizante (200 bp, paso 25 bp) sobre la supermatriz 13 PCGs + 2 rRNAs
super_aln = read_fa(Path("results/comparative_15mito/15mito_13PCGs_2rRNAs.fa"))
L_tot = len(next(iter(super_aln.values())))
# Mapa de fronteras de genes en la supermatriz
bounds = []
pos = 1
for g in PCGS + RRNAS:
    Lg = len(next(iter(read_fa(ALN_DIR / (f"{g}_codon_aln.fa" if g in PCGS else f"{g}_clipkit.fa")).values())))
    bounds.append((g, pos, pos + Lg - 1))
    pos += Lg

with open(OUT / "03_sliding_window_pi_w200_s25.tsv", "w") as f:
    f.write("Win_start\tWin_end\tMidpoint\tGene\tpi_Batrox6\tpi_Bothrops6sp\n")
    for start in range(0, L_tot - 200 + 1, 25):
        end = start + 200
        mid = start + 100
        g_lbl = next((g for g, a, b in bounds if a <= mid <= b), "NA")
        pi_ba, _, _, _ = calc_pi_cols([super_aln[t][start:end] for t in BATROX_6])
        pi_bo, _, _, _ = calc_pi_cols([super_aln[t][start:end] for t in BOTHROPS_6SP])
        f.write(f"{start+1}\t{end}\t{mid}\t{g_lbl}\t{pi_ba:.6f}\t{pi_bo:.6f}\n")

with open(OUT / "03_supermatrix_gene_boundaries.tsv", "w") as f:
    f.write("Gene\tStart\tEnd\tMidpoint\n")
    for g, a, b in bounds:
        f.write(f"{g}\t{a}\t{b}\t{(a+b)/2:.1f}\n")

# =============================================================================
# MODULO D: RSCU Y SESGO COMPOSICIONAL (AT/GC-SKEW) EN B. atrox WGS Y BOTHROPS
# =============================================================================
aa_codons = defaultdict(list)
for c, a in T2.items():
    if a != "*": aa_codons[a].append(c)

rscu_rows = []
for sp in BOTHROPS_6SP:
    cnt = Counter()
    for g in PCGS:
        seq = read_fa(ALN_DIR / f"{g}_codon_aln.fa")[sp].replace("-", "")
        for i in range(0, len(seq) - 2, 3):
            c = seq[i:i+3]
            if c in S_SITES: cnt[c] += 1
    for aa, clist in sorted(aa_codons.items()):
        tot_aa = sum(cnt[c] for c in clist)
        for c in sorted(clist):
            val = (cnt[c] * len(clist) / tot_aa) if tot_aa else 0.0
            rscu_rows.append((sp, aa, c, cnt[c], val))

with open(OUT / "04_RSCU_Bothrops6sp.tsv", "w") as f:
    f.write("Species\tAA\tCodon\tCount\tRSCU\n")
    for sp, aa, c, n, val in rscu_rows:
        f.write(f"{sp}\t{aa}\t{c}\t{n}\t{val:.4f}\n")

with open(OUT / "05_strand_skew_Bothrops6sp.tsv", "w") as f:
    f.write("Species\tPartition\tLen_bp\tAT_pct\tGC_pct\tAT_skew\tGC_skew\n")
    for sp in BOTHROPS_6SP:
        h_seq = "".join(read_fa(ALN_DIR / f"{g}_codon_aln.fa")[sp].replace("-", "") for g in PCGS if g != "ND6")
        l_seq = read_fa(ALN_DIR / "ND6_codon_aln.fa")[sp].replace("-", "")
        for lbl, s in [("12_PCGs_Hstrand", h_seq), ("ND6_Lstrand", l_seq)]:
            A, T, G, C = s.count("A"), s.count("T"), s.count("G"), s.count("C")
            L = A + T + G + C
            at_sk = (A - T) / (A + T) if (A + T) else 0.0
            gc_sk = (G - C) / (G + C) if (G + C) else 0.0
            f.write(f"{sp}\t{lbl}\t{L}\t{(A+T)/L*100:.2f}\t{(G+C)/L*100:.2f}\t{at_sk:.4f}\t{gc_sk:.4f}\n")

print(f"\n[OK] 5 tablas comparativas guardadas en: {OUT}/")
