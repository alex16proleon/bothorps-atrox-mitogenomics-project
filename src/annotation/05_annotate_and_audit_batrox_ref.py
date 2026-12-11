#!/usr/bin/env python3
"""Annotate B. atrox-guided MITGARD assemblies via minimap2 CIGAR liftover."""

import csv
import re
import shutil
import subprocess
import sys
from bisect import bisect_left
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
STARTS = {"ATG", "ATA", "ATT", "ATC", "GTG"}
STOPS = {"TAA", "TAG", "AGA", "AGG"}
KEEP_TYPES = {"CDS", "rRNA", "tRNA", "D-loop", "misc_feature"}


def run_mm2(mm2: str, ref_fa: Path, qry_fa: Path) -> Dict[str, object]:
    """Run minimap2 --eqx in memory and parse the primary alignment."""
    cmd = [mm2, "-a", "-x", "asm5", "--eqx", str(ref_fa), str(qry_fa)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout

    primary = None
    for line in out.splitlines():
        if line and not line.startswith("@"):
            cols = line.split("\t")
            if (int(cols[1]) & 0x904) == 0:
                primary = cols
                break
    if primary is None:
        sys.exit(f"[ERROR] No primary alignment: {qry_fa}")

    flag, r_pos, q_pos = int(primary[1]), int(primary[3]) - 1, 0
    r_start = r_pos
    pairs: List[Tuple[int, int]] = []
    matches = snps = ins_bp = del_bp = 0
    indels: List[Tuple[int, str]] = []

    for n_str, op in CIGAR_RE.findall(primary[5]):
        ln = int(n_str)
        if op == "S":
            q_pos += ln
        elif op in ("=", "X", "M"):
            pairs.extend((r_pos + i, q_pos + i) for i in range(ln))
            r_pos += ln
            q_pos += ln
            if op == "=":
                matches += ln
            elif op == "X":
                snps += ln
        elif op == "I":
            ins_bp += ln
            indels.append((r_pos, f"+{ln}bp"))
            q_pos += ln
        elif op in ("D", "N"):
            del_bp += ln
            indels.append((r_pos, f"-{ln}bp"))
            r_pos += ln

    ident = (matches / (matches + snps) * 100.0) if (matches + snps) else 0.0
    return {
        "is_rev": bool(flag & 0x10), "r_start": r_start, "r_end": r_pos,
        "snps": snps, "ins_bp": ins_bp, "del_bp": del_bp,
        "ident": ident, "indels": indels, "pairs": pairs,
    }


def feat_name(feat: SeqFeature) -> str:
    """Return canonical label for a GenBank feature."""
    for k in ("gene", "product", "note"):
        if k in feat.qualifiers:
            return feat.qualifiers[k][0]
    return feat.type


def overlap_label(ref_gb: SeqRecord, pos_0: int) -> str:
    """Identify which reference features overlap a 0-based coordinate."""
    hits = [f"{f.type}:{feat_name(f)}" for f in ref_gb.features
            if f.type in KEEP_TYPES and pos_0 in f.location]
    return ";".join(dict.fromkeys(hits)) or "intergenic"


def project(r_coords: List[int], pairs: List[Tuple[int, int]], rs: int, re_: int):
    """Project [rs, re_) onto query coordinates in O(log L) using binary search."""
    i0, i1 = bisect_left(r_coords, rs), bisect_left(r_coords, re_)
    if i0 >= i1:
        return None
    fr, fq = pairs[i0]
    lr, lq = pairs[i1 - 1]
    return fq, lq + 1, fr - rs, (re_ - 1) - lr


def audit_pcg(cds: Seq) -> Tuple[str, str, int, str, str]:
    """Validate vertebrate mitochondrial CDS (table=2) start, stop, and frame."""
    s = str(cds).upper()
    rem, start_c = len(s) % 3, s[:3]
    flags = [] if start_c in STARTS else [f"start({start_c})"]

    if rem == 0:
        stop_c = s[-3:]
        if stop_c in STOPS:
            body = Seq(s[:-3])
        else:
            body = Seq(s)
            flags.append(f"no_stop({stop_c})")
    else:
        tail, body = s[-rem:], Seq(s[:-rem])
        stop_c = f"{tail}{'-' * (3 - rem)}" if tail in ("T", "TA") else f"FS({tail})"
        if tail not in ("T", "TA"):
            flags.append(stop_c)

    prot = str(body.translate(table=2))
    if start_c in STARTS and prot:
        prot = "M" + prot[1:]
    n_star = prot.count("*")
    if n_star:
        flags.append(f"INT_STOP({n_star})")
    return start_c, stop_c, n_star, ("OK" if not flags else ";".join(flags)), prot


def annotate(sid: str, q_fa: Path, ref_fa: Path, ref_gb: SeqRecord, mm2: str, out: Path):
    """Orient assembly to H-strand, lift over GenBank annotations, and audit PCGs."""
    q_rec = SeqIO.read(str(q_fa), "fasta")
    aln = run_mm2(mm2, ref_fa, q_fa)
    seq = q_rec.seq.reverse_complement() if aln["is_rev"] else q_rec.seq

    ori_fa = out / f"{sid}_oriented.fa"
    SeqIO.write(SeqRecord(Seq(str(seq).upper()), id=sid, description=""), str(ori_fa), "fasta")
    if aln["is_rev"]:
        aln = run_mm2(mm2, ref_fa, ori_fa)

    pairs: List[Tuple[int, int]] = aln["pairs"]  # type: ignore[assignment]
    r_coords = [p[0] for p in pairs]

    gb_rec = SeqRecord(
        Seq(str(seq).upper()), id=sid, name=sid,
        description=f"Bothrops atrox {sid} mitochondrion (ref SRR31297167)",
        annotations={"molecule_type": "DNA", "topology": "circular", "organism": "Bothrops atrox"},
    )
    gb_rec.features.append(SeqFeature(
        FeatureLocation(0, len(seq), strand=1), type="source",
        qualifiers={"organism": ["Bothrops atrox"], "organelle": ["mitochondrion"], "isolate": [sid]},
    ))

    rows = []
    for feat in ref_gb.features:
        if feat.type not in KEEP_TYPES:
            continue
        lbl, r_len = feat_name(feat), len(feat.location)
        parts, m5_tot, m3_tot = [], 0, 0
        for pt in feat.location.parts:
            res = project(r_coords, pairs, int(pt.start), int(pt.end))
            if res and res[1] > res[0]:
                parts.append(FeatureLocation(res[0], res[1], strand=pt.strand))
                m5_tot += res[2]
                m3_tot += res[3]

        if not parts:
            rows.append((sid, feat.type, lbl, r_len, 0, -r_len, "NA", "NA", 0, "MISSING"))
            continue

        loc = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        quals = {k: list(v) for k, v in feat.qualifiers.items() if k != "translation"}
        nf = SeqFeature(loc, type=feat.type, qualifiers=quals)
        sc, stc, nst, status = "NA", "NA", 0, "OK"
        if feat.type == "CDS":
            sc, stc, nst, status, prot = audit_pcg(nf.extract(gb_rec.seq))
            nf.qualifiers["transl_table"] = ["2"]
            nf.qualifiers["translation"] = [prot]
        if m5_tot or m3_tot:
            tag = f"TRUNC(5p:-{m5_tot},3p:-{m3_tot})"
            status = tag if status == "OK" else f"{status};{tag}"

        gb_rec.features.append(nf)
        rows.append((sid, feat.type, lbl, r_len, len(loc), len(loc) - r_len, sc, stc, nst, status))

    SeqIO.write(gb_rec, str(out / f"{sid}_batrox_ref_annotated.gb"), "genbank")
    return rows, ori_fa


def main() -> None:
    proj = Path("/home/alex/projects/bothorps-atrox-mitogenomics-project")
    ref_fa = proj / "data/ref/SRR31297167_Batrox_clean.fa"
    ref_gb = SeqIO.read(str(proj / "SRR31297167_mito_complete.gb"), "genbank")
    out = proj / "results/03_annotation/03_batrox_ref"
    out.mkdir(parents=True, exist_ok=True)

    mm2 = "/home/alex/miniconda3/envs/mitocondria/bin/minimap2"
    if not Path(mm2).is_file():
        mm2 = shutil.which("minimap2") or sys.exit("[ERROR] minimap2 not found.")

    all_rows, ori = [], {}
    for sid, fa in [
        ("Ba1_new", proj / "results/02_mitgard_batrox_ref/Ba1/Ba1_mitogenome.fa"),
        ("Ba2_new", proj / "results/02_mitgard_batrox_ref/Ba2/Ba2_mitogenome.fa"),
    ]:
        rows, ofa = annotate(sid, fa, ref_fa, ref_gb, mm2, out)
        all_rows.extend(rows)
        ori[sid] = ofa

    # Guardar tabla de rasgos y PCGs
    with (out / "01_feature_and_pcg_audit.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "type", "label", "ref_bp", "qry_bp", "diff_bp", "start", "stop", "int_stops", "status"])
        w.writerows(all_rows)

    # Comparación forense pareada: Ref vs Nuevos vs Previos (B. jararaca)
    pairs_cmp = [
        ("Ref_vs_Ba1_new",       ref_fa, ori["Ba1_new"], True),
        ("Ref_vs_Ba2_new",       ref_fa, ori["Ba2_new"], True),
        ("Ba1_new_vs_Ba2_new",   ori["Ba1_new"], ori["Ba2_new"], False),
        ("Ref_vs_Ba1_prev_raw",  ref_fa, proj / "Ba1_mitogenome.fa", True),
        ("Ref_vs_Ba2_prev_raw",  ref_fa, proj / "Ba2_mitogenome.fa", True),
        ("Ref_vs_BaPM_polished", ref_fa, proj / "results/02_polished/Ba_PM.fa", True),
        ("Ref_vs_Ba24h_polished",ref_fa, proj / "results/02_polished/Ba_24h.fa", True),
    ]

    print("=== 1. FORENSIC PAIRWISE DIFF ===")
    print(f"{'comparison':<22} {'ref':>5} {'qry':>5} {'ref_span':<13} {'SNPs':>4} {'INS':>4} {'DEL':>4} {'ident%':>7}")
    diff_rows, indel_notes = [], []
    for name, rp, qp, map_gb in pairs_cmp:
        if not (rp.is_file() and qp.is_file()):
            continue
        a = run_mm2(mm2, rp, qp)
        rl, ql = len(SeqIO.read(str(rp), "fasta").seq), len(SeqIO.read(str(qp), "fasta").seq)
        span = f"{int(a['r_start']) + 1}..{a['r_end']}"
        print(f"{name:<22} {rl:>5} {ql:>5} {span:<13} {a['snps']:>4} {a['ins_bp']:>4} {a['del_bp']:>4} {a['ident']:>7.3f}")
        diff_rows.append([name, rl, ql, span, a["snps"], a["ins_bp"], a["del_bp"], f"{a['ident']:.3f}"])
        if map_gb and name in ("Ref_vs_Ba1_new", "Ref_vs_Ba2_new"):
            notes = []
            if int(a["r_start"]) > 0:
                notes.append(f"5p_miss({a['r_start']}bp:{overlap_label(ref_gb, 0)})")
            if int(a["r_end"]) < rl:
                notes.append(f"3p_miss({rl - int(a['r_end'])}bp:{overlap_label(ref_gb, rl - 1)})")
            for p0, dsc in a["indels"]:  # type: ignore[union-attr]
                notes.append(f"{dsc}@{p0+1}({overlap_label(ref_gb, p0)})")
            indel_notes.append(f"  {name}: " + (" | ".join(notes) or "None"))

    with (out / "02_forensic_pairwise_diff.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["comparison", "ref_bp", "qry_bp", "ref_span", "snps", "ins_bp", "del_bp", "ident_pct"])
        w.writerows(diff_rows)

    print("\n=== 2. EXACT INDELS & EDGE DIFFERENCES (ON SRR31297167) ===")
    print("\n".join(indel_notes))

    print("\n=== 3. 13 PCGs & ANY NON-OK FEATURES ===")
    for r in all_rows:
        if r[1] == "CDS" or r[9] != "OK" or r[5] != 0:
            print(f"{r[0]:<8} {r[1]:<12} {r[2][:14]:<14} {r[3]:>5} {r[4]:>5} {r[5]:>+4} {r[6]:<4} {r[7]:<6} {r[8]:>2}  {r[9]}")


if __name__ == "__main__":
    main()
