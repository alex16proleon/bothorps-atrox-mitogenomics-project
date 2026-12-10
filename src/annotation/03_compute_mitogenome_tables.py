import os

PCGS = {'ND1','ND2','ND3','ND4','ND4L','ND5','ND6','COX1','COX2','COX3','ATP6','ATP8','CYTB'}
STOP_CODONS = {'TAA', 'TAG', 'AGA', 'AGG'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def revcomp(s):
    return s.translate(COMP)[::-1]

def read_fa(path):
    s = []
    with open(path) as f:
        for l in f:
            if not l.startswith('>'): s.append(l.strip().upper())
    return ''.join(s)

def base_stats(seq):
    s = seq.upper()
    n = len(s)
    a, t, c, g = s.count('A'), s.count('T'), s.count('C'), s.count('G')
    at_pct = (a + t) / n * 100 if n else 0
    gc_pct = (g + c) / n * 100 if n else 0
    at_skew = (a - t) / (a + t) if (a + t) else 0
    gc_skew = (g - c) / (g + c) if (g + c) else 0
    return n, a/n*100, t/n*100, c/n*100, g/n*100, at_pct, gc_pct, at_skew, gc_skew

seqs_clean = {}
crs = {}

for sp in ('Ba1', 'Ba2'):
    fa_path = f'{sp}_mito_clean.fa'
    bed_path = f'{sp}_mito_clean.bed'
    genome = read_fa(fa_path)
    seqs_clean[sp] = genome

    feats = []
    with open(bed_path) as fb:
        for l in fb:
            c = l.strip().split('\t')
            if len(c) >= 6:
                feats.append((int(c[1]), int(c[2]), c[3], c[5]))
    feats.sort()

    parts = {'PCGs (sentido)': [], 'rRNAs': [], 'tRNAs': [], 'CR1': [], 'CR2': []}
    tsv_path = f'Tabla_anotacion_{sp}.tsv'

    with open(tsv_path, 'w') as out:
        out.write("Feature\tType\tStrand\tStart\tEnd\tLength_bp\tAA\tStart_codon\tStop_codon\tIntergenic_bp\n")
        for i, (st, en, name, strand) in enumerate(feats):
            sub = genome[st:en]
            if strand == '-': sub = revcomp(sub)
            length = en - st
            h_l = 'H' if strand == '+' else 'L'

            if i < len(feats) - 1:
                spacer = str(feats[i+1][0] - en)
            else:
                spacer = 'NA'

            if name in PCGS:
                ftype = 'PCG'
                rem = length % 3
                start_c = sub[:3]
                if rem == 0:
                    stop_c = sub[-3:]
                    aa_len = (length // 3) - (1 if stop_c in STOP_CODONS else 0)
                else:
                    tail = sub[-rem:]
                    stop_c = f"{tail}--" if rem == 1 else f"{tail}-"
                    aa_len = length // 3
                parts['PCGs (sentido)'].append(sub)
            elif 'ribosomal' in name.lower() or name in ('12S', '16S'):
                ftype, aa_len, start_c, stop_c = 'rRNA', '-', '-', '-'
                parts['rRNAs'].append(sub)
            elif name.startswith('tRNA'):
                ftype, aa_len, start_c, stop_c = 'tRNA', '-', '-', '-'
                parts['tRNAs'].append(sub)
            else:
                ftype, aa_len, start_c, stop_c = 'Control_region', '-', '-', '-'
                if name in ('CR1', 'CR2'):
                    parts[name].append(sub)
                    crs[(sp, name)] = sub

            out.write(f"{name}\t{ftype}\t{h_l}\t{st+1}\t{en}\t{length}\t{aa_len}\t{start_c}\t{stop_c}\t{spacer}\n")

    print(f"\n=== Composición nucleotídica y sesgos de hebra: {sp} ===")
    print(f"{'Región':<16} | {'pb':>6} | {'A%':>5} | {'T%':>5} | {'C%':>5} | {'G%':>5} | {'AT%':>5} | {'AT-skew':>8} | {'GC-skew':>8}")
    rows = [('Mitogenoma (H)', genome)] + [(k, ''.join(v)) for k, v in parts.items()]
    for label, s in rows:
        n, a, t, c, g, atp, gcp, ats, gcs = base_stats(s)
        print(f"{label:<16} | {n:>6} | {a:>5.2f} | {t:>5.2f} | {c:>5.2f} | {g:>5.2f} | {atp:>5.2f} | {ats:>+8.4f} | {gcs:>+8.4f}")
    print(f"Tabla guardada: {tsv_path}")

# Control puntual de la cola 3' de Ba1 (poly-A vs secuencia nativa de CR)
tail_ba1 = seqs_clean['Ba1'][-20:]
print(f"\n=== Control de cola 3' de Ba1 ({tail_ba1}) ===")
print(f"  ¿Presente exactamente en Ba1 CR2?: {'SI' if tail_ba1 in crs[('Ba1','CR2')] else 'NO'}")
print(f"  ¿Presente exactamente en Ba2 CR1?: {'SI' if tail_ba1 in crs[('Ba2','CR1')] else 'NO'}")


