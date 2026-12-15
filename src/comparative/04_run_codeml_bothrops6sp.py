#!/usr/bin/env python3
import math, re, subprocess
from pathlib import Path

ALN_DIR = Path("results/comparative_15mito/alignments")
OUT_DIR = Path("results/comparative_15mito/codeml_bothrops6sp")
MET_DIR = Path("results/comparative_15mito/metrics")
OUT_DIR.mkdir(parents=True, exist_ok=True)

PCGS = ["ND1","ND2","COX1","COX2","ATP8","ATP6","COX3","ND3","ND4L","ND4","ND5","ND6","CYTB"]
TAXA = [
    "B_atrox_SRR31297167", "Bothrops_jararaca", "Bothrops_insularis",
    "Bothrops_diporus", "Bothrops_pubescens", "Bothrops_pictus"
]
# Topologia ML no enraizada (100/100 soporte en NT y AA)
TREE_NWK = "6 1\n(((Bothrops_jararaca,Bothrops_insularis),(Bothrops_diporus,Bothrops_pubescens)),B_atrox_SRR31297167,Bothrops_pictus);\n"

def read_fa(p):
    d, cur = {}, None
    for l in open(p):
        if l.startswith(">"): cur = l[1:].strip(); d[cur] = []
        else: d[cur].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}

# Cargar NG86 previo para comparacion lado a lado
ng86 = {}
with open(MET_DIR / "02_per_gene_pi_and_dNdS.tsv") as f:
    hdr = f.readline().strip().split("\t")
    for l in f:
        c = l.strip().split("\t")
        if c[1] == "PCG":
            ng86[c[0]] = float(c[11])

def run_model(gdir, phy_name, tree_name, nssites, init_w):
    mdir = gdir / f"M{nssites}"
    mdir.mkdir(exist_ok=True)
    ctl = mdir / "codeml.ctl"
    ctl.write_text(f"""      seqfile = ../{phy_name}
     treefile = ../{tree_name}
      outfile = mlc
        noisy = 0
      verbose = 0
      runmode = 0
      seqtype = 1
    CodonFreq = 2
        clock = 0
        model = 0
      NSsites = {nssites}
        icode = 1
    fix_kappa = 0
        kappa = 5
    fix_omega = 0
        omega = {init_w}
    cleandata = 1
""")
    subprocess.run(["codeml", "codeml.ctl"], cwd=mdir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    return (mdir / "mlc").read_text(encoding="utf-8", errors="ignore")

rows = []
print("\n=== CODEML (PAML, F3x4, icode=1) EN BOTHROPS (6 spp): M0 vs NG86 Y LRT M7 vs M8 ===")
print(f"{'Gene':<5} {'Codons':>6} | {'w_NG86':>7} {'w_M0':>7} {'kappa':>6} {'TL_dN':>6} {'TL_dS':>6} | {'2dLnL(7v8)':>10} {'p_val':>8} {'BEB>95%'}")
print("-" * 92)

for g in PCGS:
    aln = read_fa(ALN_DIR / f"{g}_codon_aln.fa")
    # Filtrar columnas con gaps solo presentes en outgroups (manteniendo fase de codon)
    L = len(aln[TAXA[0]])
    keep_seqs = {t: [] for t in TAXA}
    for i in range(0, L, 3):
        cods = [aln[t][i:i+3] for t in TAXA]
        if any("-" in c or "N" in c for c in cods):
            continue
        for t, c in zip(TAXA, cods):
            keep_seqs[t].append(c)
    seqs = {t: "".join(v) for t, v in keep_seqs.items()}
    slen = len(seqs[TAXA[0]])
    ncod = slen // 3

    gdir = OUT_DIR / g
    gdir.mkdir(exist_ok=True)
    (gdir / "bothrops6.nwk").write_text(TREE_NWK)
    with open(gdir / f"{g}.phy", "w") as pf:
        pf.write(f" {len(TAXA)} {slen}\n")
        for t in TAXA:
            pf.write(f"{t}  {seqs[t]}\n")

    txt0 = run_model(gdir, f"{g}.phy", "bothrops6.nwk", 0, 0.2)
    txt7 = run_model(gdir, f"{g}.phy", "bothrops6.nwk", 7, 0.2)
    txt8 = run_model(gdir, f"{g}.phy", "bothrops6.nwk", 8, 1.5)

    lnL0 = float(re.search(r'lnL\([^)]*\):\s*([-0-9.]+)', txt0).group(1))
    kap0 = float(re.search(r'kappa \(ts/tv\)\s*=\s*([0-9.]+)', txt0).group(1))
    w0   = float(re.search(r'omega \(dN/dS\)\s*=\s*([0-9.]+)', txt0).group(1))
    tl_n = float(re.search(r'tree length for dN:\s*([0-9.]+)', txt0).group(1))
    tl_s = float(re.search(r'tree length for dS:\s*([0-9.]+)', txt0).group(1))

    lnL7 = float(re.search(r'lnL\([^)]*\):\s*([-0-9.]+)', txt7).group(1))
    lnL8 = float(re.search(r'lnL\([^)]*\):\s*([-0-9.]+)', txt8).group(1))
    lrt  = max(0.0, 2.0 * (lnL8 - lnL7))
    pval = math.exp(-lrt / 2.0)  # distribucion chi2 exacta para df=2

    # Extraer sitios BEB con P >= 0.95 si los hubiera en M8
    beb_hits = []
    if "Bayes Empirical Bayes (BEB)" in txt8:
        beb_blk = txt8.split("Bayes Empirical Bayes (BEB)", 1)[1].split("The grid", 1)[0]
        for m in re.finditer(r'^\s*(\d+)\s+([A-Z])\s+(0\.\d+|1\.000)\*', beb_blk, re.M):
            beb_hits.append(f"{m.group(2)}{m.group(1)}({m.group(3)})")
    beb_str = ",".join(beb_hits) if beb_hits else "-"

    w_ng = ng86.get(g, float("nan"))
    print(f"{g:<5} {ncod:>6} | {w_ng:>7.4f} {w0:>7.4f} {kap0:>6.2f} {tl_n:>6.3f} {tl_s:>6.3f} | {lrt:>10.3f} {pval:>8.4f} {beb_str}")
    rows.append((g, ncod, w_ng, w0, kap0, tl_n, tl_s, lnL0, lnL7, lnL8, lrt, pval, beb_str))

out_tsv = MET_DIR / "06_codeml_M0_M7M8_Bothrops6sp.tsv"
with open(out_tsv, "w") as f:
    f.write("Gene\tCodons\tw_NG86\tw_M0\tkappa_M0\tTreeLen_dN\tTreeLen_dS\tlnL_M0\tlnL_M7\tlnL_M8\tLRT_M7vM8\tpval_M7vM8\tBEB_gt95\n")
    for r in rows:
        f.write(f"{r[0]}\t{r[1]}\t{r[2]:.6f}\t{r[3]:.6f}\t{r[4]:.4f}\t{r[5]:.4f}\t{r[6]:.4f}\t{r[7]:.4f}\t{r[8]:.4f}\t{r[9]:.4f}\t{r[10]:.4f}\t{r[11]:.6f}\t{r[12]}\n")
print(f"\n[OK] Tabla guardada en: {out_tsv}")
