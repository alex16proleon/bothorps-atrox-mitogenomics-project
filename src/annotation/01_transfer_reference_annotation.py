import os, re, subprocess, sys

TABLE2 = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'W','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'M','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'*','AGG':'*',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'
}
START_CODONS = {'ATG', 'ATA', 'ATT', 'ATC', 'GTG'}
STOP_CODONS = {'TAA', 'TAG', 'AGA', 'AGG'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
KEEP_TYPES = {'CDS', 'rRNA', 'tRNA', 'D-loop'}

def revcomp(s):
    return s.translate(COMP)[::-1]

def wrap80(s):
    return '\n'.join(s[i:i+80] for i in range(0, len(s), 80))

def parse_genbank(gb_path):
    features = []
    seq_parts = []
    in_feat, in_orig = False, False
    cur = None
    cur_qual = None

    with open(gb_path) as f:
        for raw in f:
            line = raw.rstrip('\n')
            if line.startswith('FEATURES'):
                in_feat = True
                continue
            if line.startswith('ORIGIN'):
                if cur: features.append(cur)
                cur = None
                in_feat, in_orig = False, True
                continue
            if line.startswith('//'):
                break
            if in_orig:
                seq_parts.append(re.sub(r'[^ACGTNacgtn]', '', line).upper())
            elif in_feat:
                if re.match(r'^     \S', line):
                    if cur: features.append(cur)
                    ftype = line[5:21].strip()
                    loc = line[21:].strip()
                    cur = {'type': ftype, 'loc': loc, 'quals': {}}
                    cur_qual = None
                elif cur and line.startswith('                     '):
                    txt = line.strip()
                    if txt.startswith('/'):
                        if '=' in txt:
                            k, v = txt[1:].split('=', 1)
                            cur_qual = k
                            cur['quals'][k] = v.strip('"')
                        else:
                            cur_qual = txt[1:]
                            cur['quals'][cur_qual] = True
                    elif cur_qual is None:
                        cur['loc'] += txt
                    else:
                        if isinstance(cur['quals'][cur_qual], str):
                            cur['quals'][cur_qual] += ' ' + txt.rstrip('"')

    ref_seq = ''.join(seq_parts)
    parsed = []
    dloop_n = 0
    for ft in features:
        if ft['type'] not in KEEP_TYPES:
            continue
        loc = ft['loc']
        if 'join(' in loc:
            print(f"[AVISO] Feature con join() omitido (revisar origen circular): {ft['type']} {loc}")
            continue
        strand = '-' if 'complement(' in loc else '+'
        m = re.search(r'(\d+)\.\.[<>]?(\d+)', loc)
        if not m:
            continue
        start, end = int(m.group(1)), int(m.group(2))
        name = ft['quals'].get('gene') or ft['quals'].get('product') or ft['type']
        name = re.sub(r'\s+', '_', name.strip('"'))
        if ft['type'] == 'D-loop':
            dloop_n += 1
            name = f"D-loop_{dloop_n}"
        parsed.append((ft['type'], start, end, strand, name))
    return ref_seq, parsed

def read_fasta_single(path):
    header, seq = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith('>'):
                if header is None:
                    header = line[1:].split()[0]
            else:
                seq.append(re.sub(r'\s+', '', line).upper())
    return header, ''.join(seq)

def align_mafft(ref_seq, qry_seq, prefix):
    tmp_in = f"{prefix}_tmp_pair.fa"
    with open(tmp_in, 'w') as f:
        f.write(f">REF\n{ref_seq}\n>QRY\n{qry_seq}\n")
    res = subprocess.run(['mafft', '--auto', '--quiet', tmp_in], capture_output=True, text=True, check=True)
    os.remove(tmp_in)
    seqs = {}
    cur = None
    for line in res.stdout.splitlines():
        if line.startswith('>'):
            cur = line[1:].strip()
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip().upper())
    return ''.join(seqs['REF']), ''.join(seqs['QRY'])

def audit_and_translate(dna):
    rem = len(dna) % 3
    usable = dna[:len(dna) - rem]
    tail = dna[len(dna) - rem:] if rem else ''
    flags = []

    if 'N' in dna:
        flags.append(f"CONTIENE_N({dna.count('N')})")

    start_c = usable[:3]
    if start_c not in START_CODONS:
        flags.append(f"INICIO_ATIPICO({start_c})")

    aa = []
    for i in range(0, len(usable), 3):
        c = usable[i:i+3]
        if i == 0 and c in START_CODONS:
            aa.append('M')
        else:
            aa.append(TABLE2.get(c, 'X'))
    prot = ''.join(aa)

    if rem == 0:
        last_c = usable[-3:]
        if last_c in STOP_CODONS:
            prot = prot[:-1]
            stop_info = last_c
        else:
            stop_info = f"SIN_STOP({last_c})"
            flags.append(stop_info)
    else:
        if tail in ('T', 'TA'):
            stop_info = f"{tail}--" if tail == 'T' else "TA-"
        else:
            stop_info = f"RESTO_{tail}"
            flags.append(f"FRAMESHIFT/BORDE(mod3={rem}, cola={tail})")

    if '*' in prot:
        flags.append(f"STOP_INTERNO({prot.count('*')})")

    status = 'OK' if not flags else '; '.join(flags)
    return prot, start_c, stop_info, status

if len(sys.argv) < 3:
    print("Uso: python3 transferir_anotacion.py Bjararaca.gb Ba1_mitogenome_new.fa [Ba2_mitogenome_new.fa ...]")
    sys.exit(1)

gb_file = sys.argv[1]
ref_seq, ref_feats = parse_genbank(gb_file)
print(f"Referencia cargada: {gb_file} ({len(ref_seq)} pb, {len(ref_feats)} features)")

for qry_fa in sys.argv[2:]:
    prefix = os.path.splitext(os.path.basename(qry_fa))[0]
    chrom, qry_seq = read_fasta_single(qry_fa)
    aln_ref, aln_qry = align_mafft(ref_seq, qry_seq, prefix)

    # Identidad global para confirmar misma hebra y mismo origen circular
    matches = sum(1 for a, b in zip(aln_ref, aln_qry) if a == b and a != '-')
    aligned_bases = sum(1 for a, b in zip(aln_ref, aln_qry) if a != '-' and b != '-')
    pid = (matches / aligned_bases) * 100 if aligned_bases else 0
    print(f"\n=== {prefix} ({len(qry_seq)} pb | Identidad vs ref: {pid:.2f}%) ===")
    if pid < 75:
        print("[ALERTA CRITICA] Identidad muy baja: revisa si el mitogenoma esta en hebra reversa o con origen circular desplazado.")

    ref_to_col = {}
    r_pos = 0
    for col, ch in enumerate(aln_ref):
        if ch != '-':
            r_pos += 1
            ref_to_col[r_pos] = col

    col_to_qry = {}
    q_pos = 0
    for col, ch in enumerate(aln_qry):
        if ch != '-':
            col_to_qry[col] = q_pos
            q_pos += 1

    bed_out = f"{prefix}_transferido.bed"
    nt_out = f"{prefix}_nt_transferido.fasta"
    aa_out = f"{prefix}_aa_transferido.fasta"

    print(f"{'Gen':<14} | {'Coord (1-based)':<15} | {'Hebra':^5} | {'pb':>5} | {'Inicio':^6} | {'Stop':<10} | Estado")
    with open(bed_out, 'w') as fb, open(nt_out, 'w') as fn, open(aa_out, 'w') as fa:
        for ftype, r_start, r_end, strand, name in ref_feats:
            c1, c2 = ref_to_col[r_start], ref_to_col[r_end]
            q_cols = [col_to_qry[c] for c in range(c1, c2 + 1) if c in col_to_qry]
            if not q_cols:
                print(f"[OMITIDO] {name}: region ausente en {prefix}")
                continue
            q_start = q_cols[0]        # 0-based inclusivo (BED)
            q_end = q_cols[-1] + 1     # 0-based exclusivo (BED)

            fb.write(f"{chrom}\t{q_start}\t{q_end}\t{name}\t0\t{strand}\n")

            seq = qry_seq[q_start:q_end]
            if strand == '-':
                seq = revcomp(seq)

            header = f">{chrom}; {q_start+1}-{q_end}; {strand}; {name}"
            fn.write(f"{header}\n{wrap80(seq)}\n")

            if ftype == 'CDS':
                prot, start_c, stop_info, status = audit_and_translate(seq)
                fa.write(f"{header}\n{wrap80(prot)}\n")
                print(f"{name:<14} | {q_start+1}-{q_end:<9} | {strand:^5} | {len(seq):>5} | {start_c:^6} | {stop_info:<10} | {status}")

    print(f"Archivos generados: {bed_out}, {nt_out}, {aa_out}")

