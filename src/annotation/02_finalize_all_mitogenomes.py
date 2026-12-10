#!/usr/bin/env python3
"""
Script: src/annotation/02_finalize_all_mitogenomes.py
Descripción: Generaliza 02_trim_and_finalize_mitogenomes.py para procesar N mitogenomas,
             recortando desde 12S rRNA (5') y colas de N (3'), anotando 36 genes + CR1 + CR2.
"""

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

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


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def wrap(s: str, width: int = 80) -> str:
    return '\n'.join(s[i:i+width] for i in range(0, len(s), width))


def read_fa(path: Path):
    h, s = None, []
    with open(path, encoding="utf-8") as f:
        for l in f:
            l = l.strip()
            if not l:
                continue
            if l.startswith('>'):
                if h is None:
                    h = l[1:].split()[0]
            else:
                s.append(re.sub(r'\s+', '', l).upper())
    return h, ''.join(s)


def parse_gb(path: Path):
    feats, seq = [], []
    in_f = in_o = False
    cur = cur_q = None
    with open(path, encoding="utf-8") as f:
        for raw in f:
            l = raw.rstrip('\n')
            if l.startswith('FEATURES'):
                in_f = True
                continue
            if l.startswith('ORIGIN'):
                if cur:
                    feats.append(cur)
                cur = None
                in_f = False
                in_o = True
                continue
            if l.startswith('//'):
                break
            if in_o:
                seq.append(re.sub(r'[^ACGTNacgtn]', '', l).upper())
            elif in_f:
                if re.match(r'^     \S', l):
                    if cur:
                        feats.append(cur)
                    cur = {'type': l[5:21].strip(), 'loc': l[21:].strip(), 'quals': {}}
                    cur_q = None
                elif cur and l.startswith('                     '):
                    t = l.strip()
                    if t.startswith('/'):
                        if '=' in t:
                            k, v = t[1:].split('=', 1)
                            cur_q = k
                            cur['quals'][k] = v.strip('"')
                        else:
                            cur_q = t[1:]
                            cur['quals'][cur_q] = True
                    elif cur_q is None:
                        cur['loc'] += t
                    elif isinstance(cur['quals'][cur_q], str):
                        cur['quals'][cur_q] += ' ' + t.rstrip('"')
    parsed = []
    for ft in feats:
        if ft['type'] not in {'CDS', 'rRNA', 'tRNA'}:
            continue
        if 'join(' in ft['loc']:
            continue
        strand = '-' if 'complement(' in ft['loc'] else '+'
        m = re.search(r'(\d+)\.\.[<>]?(\d+)', ft['loc'])
        if not m:
            continue
        name = ft['quals'].get('gene') or ft['quals'].get('product') or ft['type']
        name = re.sub(r'\s+', '_', name.strip('"'))
        parsed.append((ft['type'], int(m.group(1)), int(m.group(2)), strand, name))
    return ''.join(seq), parsed


def mafft_pair(s1: str, s2: str):
    with tempfile.NamedTemporaryFile('w', suffix='.fa', delete=False) as tf:
        tf.write(f">S1\n{s1}\n>S2\n{s2}\n")
        fn = tf.name
    out = subprocess.run(['mafft', '--auto', '--quiet', fn], capture_output=True, text=True, check=True).stdout
    os.remove(fn)
    d, c = {}, None
    for l in out.splitlines():
        if l.startswith('>'):
            c = l[1:].strip()
            d[c] = []
        else:
            d[c].append(l.strip().upper())
    return ''.join(d['S1']), ''.join(d['S2'])


def translate_audit(dna: str):
    rem = len(dna) % 3
    usable = dna[:len(dna) - rem]
    tail = dna[len(dna) - rem:] if rem else ''
    aa = [
        'M' if (i == 0 and usable[i:i+3] in START_CODONS) else TABLE2.get(usable[i:i+3], 'X')
        for i in range(0, len(usable), 3)
    ]
    prot = ''.join(aa)
    ok = True
    if rem == 0:
        if usable[-3:] in STOP_CODONS:
            prot = prot[:-1]
        else:
            ok = False
    elif tail not in ('T', 'TA'):
        ok = False
    if '*' in prot or 'N' in dna or usable[:3] not in START_CODONS:
        ok = False
    return prot, ok


def write_genbank(path: Path, locus: str, seq: str, features, topology: str = 'linear'):
    with open(path, 'w', encoding="utf-8") as out:
        out.write(f"LOCUS       {locus:<16} {len(seq):>6} bp    DNA     {topology:<8} VRT 03-DEC-2026\n")
        out.write(f"DEFINITION  Bothrops atrox isolate {locus} mitochondrion, partial genome.\n")
        out.write(f"ACCESSION   {locus}\nVERSION     {locus}.1\nKEYWORDS    .\n")
        out.write("SOURCE      mitochondrion Bothrops atrox (common lancehead)\n")
        out.write("  ORGANISM  Bothrops atrox\n")
        out.write("            Eukaryota; Metazoa; Chordata; Craniata; Vertebrata; Euteleostomi;\n")
        out.write("            Lepidosauria; Squamata; Bifurcata; Unidentata; Episquamata;\n")
        out.write("            Toxicofera; Serpentes; Colubroidea; Viperidae; Crotalinae; Bothrops.\n")
        out.write("FEATURES             Location/Qualifiers\n")
        out.write(f"     source          1..{len(seq)}\n")
        out.write('                     /organism="Bothrops atrox"\n')
        out.write('                     /organelle="mitochondrion"\n')
        out.write('                     /mol_type="genomic DNA"\n')
        out.write(f'                     /isolate="{locus}"\n')

        for ftype, st, en, strand, name, extra in features:
            loc = f"{st+1}..{en}" if strand == '+' else f"complement({st+1}..{en})"
            out.write(f"     {ftype:<16}{loc}\n")
            if ftype == 'CDS':
                out.write(f'                     /gene="{name}"\n')
                out.write('                     /codon_start=1\n')
                out.write('                     /transl_table=2\n')
                out.write(f'                     /product="{name}"\n')
                prot = extra
                first = f'/translation="{prot[:44]}'
                if len(prot) <= 44:
                    out.write(f'                     {first}"\n')
                else:
                    out.write(f'                     {first}\n')
                    rest = prot[44:]
                    for i in range(0, len(rest), 58):
                        chunk = rest[i:i+58]
                        endq = '"' if i + 58 >= len(rest) else ''
                        out.write(f'                     {chunk}{endq}\n')
            elif ftype == 'rRNA':
                out.write(f'                     /product="{name.replace("_", " ")}"\n')
            elif ftype == 'tRNA':
                out.write(f'                     /product="{name}"\n')
            elif ftype == 'D-loop':
                out.write(f'                     /note="{extra}"\n')

        out.write("ORIGIN\n")
        s_low = seq.lower()
        for i in range(0, len(s_low), 60):
            chunk = s_low[i:i+60]
            blocks = ' '.join(chunk[j:j+10] for j in range(0, len(chunk), 10))
            out.write(f"{i+1:>9} {blocks}\n")
        out.write("//\n")


def main():
    if len(sys.argv) < 5:
        sys.exit("Usage: python3 02_finalize_all_mitogenomes.py <ref.gb> <raw_bed_dir> <out_dir> <sample1.fa> [...]")

    ref_gb = Path(sys.argv[1])
    bed_dir = Path(sys.argv[2])
    out_dir = Path(sys.argv[3])
    fastas = [Path(p) for p in sys.argv[4:]]

    out_dir.mkdir(parents=True, exist_ok=True)

    ref_full, ref_feats_all = parse_gb(ref_gb)
    r12_start = next(rs for ft, rs, re_, st, nm in ref_feats_all if ft == 'rRNA' and ('12s' in nm.lower() or 'rrns' in nm.lower()))
    offset = r12_start - 1
    ref_sub = ref_full[offset:]
    ref_feats = [(ft, rs - offset, re_ - offset, st, nm) for ft, rs, re_, st, nm in ref_feats_all if rs >= r12_start]

    for fa_path in fastas:
        sp = fa_path.stem
        bed_path = bed_dir / f"{sp}_transferido.bed"
        if not bed_path.is_file():
            print(f"[SKIP] Missing transfer BED for {sp}: {bed_path}", file=sys.stderr)
            continue

        _, raw_seq = read_fa(fa_path)

        # 1. Localizar inicio exacto de 12S desde el .bed transferido previo
        s12_0 = 0
        with open(bed_path, encoding="utf-8") as fb:
            for l in fb:
                c = l.strip().split('\t')
                if len(c) >= 4 and ('12s' in c[3].lower() or 'rrns' in c[3].lower()):
                    s12_0 = int(c[1])
                    break

        # 2. Recorte 5' (desde 12S) y recorte 3' (bloque terminal de Ns)
        seq = raw_seq[s12_0:]
        len_after_5p = len(seq)
        tail_win = max(0, len(seq) - 300)
        m_n = re.search(r'N{10,}', seq[tail_win:])
        if m_n:
            seq = seq[:tail_win + m_n.start()].rstrip('N')
        else:
            seq = seq.rstrip('N')
        trim_3p = len_after_5p - len(seq)
        internal_n = seq.count('N')

        # 3. Alinear contra B. jararaca (desde 12S) y proyectar 36 genes
        ar, aq = mafft_pair(ref_sub, seq)
        r2c, rp = {}, 0
        for col, ch in enumerate(ar):
            if ch != '-':
                rp += 1
                r2c[rp] = col
        c2q, qp = {}, 0
        for col, ch in enumerate(aq):
            if ch != '-':
                c2q[col] = qp
                qp += 1

        final_feats, pos_map, pcg_bad = [], {}, []
        for ftype, rs, re_, strand, name in ref_feats:
            cols = [c2q[c] for c in range(r2c[rs], r2c[re_] + 1) if c in c2q]
            if not cols:
                continue
            qs, qe = cols[0], cols[-1] + 1
            sub = seq[qs:qe]
            if strand == '-':
                sub = revcomp(sub)
            extra = ''
            if ftype == 'CDS':
                prot, ok = translate_audit(sub)
                extra = prot
                if not ok:
                    pcg_bad.append(name)
            final_feats.append((ftype, qs, qe, strand, name, extra))
            pos_map.setdefault(name, []).append((qs, qe))

        # 4. Agregar CR2 (tRNA-Pro -> tRNA-Leu) y CR1 (después de tRNA-Thr)
        pro_e = pos_map['tRNA-Pro'][0][1]
        leu_s = min(s for s, e in pos_map['tRNA-Leu'] if s > pro_e)
        thr_e = pos_map['tRNA-Thr'][0][1]

        cr2_seq = seq[pro_e:leu_s]
        cr1_seq = seq[thr_e:]
        cr1_note = "Control region 1 (partial)" if trim_3p > 20 else "Control region 1"

        final_feats.append(('D-loop', pro_e, leu_s, '+', 'CR2', 'Control region 2'))
        final_feats.append(('D-loop', thr_e, len(seq), '+', 'CR1', cr1_note))
        final_feats.sort(key=lambda x: (x[1], x[2]))

        a1, a2 = mafft_pair(cr1_seq, cr2_seq)
        aln = sum(1 for x, y in zip(a1, a2) if x != '-' and y != '-')
        mat = sum(1 for x, y in zip(a1, a2) if x == y and x != '-')
        cr_pid = (mat / aln * 100) if aln else 0.0

        base = out_dir / f"{sp}_mito_clean"
        with open(f"{base}.fa", 'w', encoding="utf-8") as f:
            f.write(f">{sp}_mitogenome_clean\n{wrap(seq, 80)}\n")

        with open(f"{base}.bed", 'w', encoding="utf-8") as fb, \
             open(f"{base}_nt.fasta", 'w', encoding="utf-8") as fn, \
             open(f"{base}_aa.fasta", 'w', encoding="utf-8") as fa:
            for ftype, qs, qe, strand, name, extra in final_feats:
                fb.write(f"{sp}_mitogenome_clean\t{qs}\t{qe}\t{name}\t0\t{strand}\n")
                sub = seq[qs:qe]
                if strand == '-':
                    sub = revcomp(sub)
                hdr = f">{sp}_mitogenome_clean; {qs+1}-{qe}; {strand}; {name}"
                fn.write(f"{hdr}\n{wrap(sub, 80)}\n")
                if ftype == 'CDS':
                    fa.write(f"{hdr}\n{wrap(extra, 80)}\n")

        write_genbank(Path(f"{base}.gb"), f"{sp}_mito", seq, final_feats, topology='linear')

        print(f"=== {sp} FINALIZADO ===")
        print(f"  Len: {len(raw_seq)} -> {len(seq)} pb (5': -{s12_0}, 3': -{trim_3p}) | Ns internos: {internal_n}")
        print(f"  CR1 ({len(cr1_seq)} pb) vs CR2 ({len(cr2_seq)} pb): {cr_pid:.2f}% id en {aln} pb | PCGs alerta: {pcg_bad or 'NINGUNO (13/13 OK)'}\n")


if __name__ == "__main__":
    main()
