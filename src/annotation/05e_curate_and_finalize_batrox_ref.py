#!/usr/bin/env python3
"""Curate 5' tRNA-Phe & 3' CR1 from BAM Q20 support, fix Ba2 COX2 AGG stop, and write final GenBank files."""

import csv
import re
import subprocess
import sys
from bisect import bisect_left
from collections import Counter
from pathlib import Path
from typing import Dict, List, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
STARTS = {"ATG", "ATA", "ATT", "ATC", "GTG"}
STOPS = {"TAA", "TAG", "AGA", "AGG"}
KEEP_TYPES = {"CDS", "rRNA", "tRNA", "D-loop", "misc_feature"}
MM2 = "/home/alex/miniconda3/envs/mitocondria/bin/minimap2"
SAMTOOLS = "/home/alex/miniconda3/envs/mitocondria/bin/samtools"


def clean_pileup(bases: str, ref_b: str) -> str:
    """Decode samtools mpileup base string stripping read ends and indel payloads."""
    out: List[str] = []
    i, n = 0, len(bases)
    while i < n:
        ch = bases[i]
        if ch == "^":
            i += 2
        elif ch == "$":
            i += 1
        elif ch in "+-":
            j = i + 1
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1 : j])
        else:
            out.append(ref_b if ch in ".," else ch.upper())
            i += 1
    return "".join(out)


def bam_consensus_q20(bam: Path, ref_fa: Path, region: str, min_dp: int = 5) -> str:
    """Call majority Q20 consensus from indexed BAM; emit 'N' where depth < min_dp."""
    cmd = [SAMTOOLS, "mpileup", "-aa", "-Q", "20", "-f", str(ref_fa), "-r", region, str(bam)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    seq: List[str] = []
    for line in proc.stdout.splitlines():
        cols = line.split("\t")
        dp = int(cols[3])
        if dp < min_dp or len(cols) < 5:
            seq.append("N")
            continue
        cnt = Counter(b for b in clean_pileup(cols[4], cols[2].upper()) if b in "ACGT")
        seq.append(cnt.most_common(1)[0][0] if cnt else "N")
    return "".join(seq)


def run_mm2(ref_fa: Path, qry_fa: Path) -> Dict[str, object]:
    """Align query to reference with minimap2 -x asm20 --eqx (handles hypervariable CR1)."""
    cmd = [MM2, "-a", "-x", "asm20", "--eqx", str(ref_fa), str(qry_fa)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        if line and not line.startswith("@"):
            cols = line.split("\t")
            if (int(cols[1]) & 0x904) == 0:
                r_pos, q_pos = int(cols[3]) - 1, 0
                pairs: List[Tuple[int, int]] = []
                for n_str, op in CIGAR_RE.findall(cols[5]):
                    ln = int(n_str)
                    if op == "S":
                        q_pos += ln
                    elif op in ("=", "X", "M"):
                        pairs.extend((r_pos + k, q_pos + k) for k in range(ln))
                        r_pos += ln
                        q_pos += ln
                    elif op == "I":
                        q_pos += ln
                    elif op in ("D", "N"):
                        r_pos += ln
                return {"is_rev": bool(int(cols[1]) & 0x10), "pairs": pairs}
    sys.exit(f"[ERROR] No primary alignment for {qry_fa}")


def project(r_coords: List[int], pairs: List[Tuple[int, int]], rs: int, re_: int):
    """Project 0-based [rs, re_) onto query coordinates in O(log L)."""
    i0, i1 = bisect_left(r_coords, rs), bisect_left(r_coords, re_)
    if i0 >= i1:
        return None
    fr, fq = pairs[i0]
    lr, lq = pairs[i1 - 1]
    return fq, lq + 1, fr - rs, (re_ - 1) - lr


def audit_pcg(cds: Seq):
    """Audit vertebrate mitochondrial CDS (table=2) and return translation metrics."""
    s = str(cds).upper()
    rem, sc = len(s) % 3, s[:3]
    flags = [] if sc in STARTS else [f"start({sc})"]
    if rem == 0:
        stc = s[-3:]
        body = Seq(s[:-3]) if stc in STOPS else Seq(s)
        if stc not in STOPS:
            flags.append(f"no_stop({stc})")
    else:
        tail, body = s[-rem:], Seq(s[:-rem])
        stc = f"{tail}{'-' * (3 - rem)}" if tail in ("T", "TA") else f"FS({tail})"
        if tail not in ("T", "TA"):
            flags.append(stc)
    prot = str(body.translate(table=2))
    if sc in STARTS and prot:
        prot = "M" + prot[1:]
    n_star = prot.count("*")
    if n_star:
        flags.append(f"INT_STOP({n_star})")
    return sc, stc, n_star, ("OK" if not flags else ";".join(flags)), prot


def curate_and_annotate(raw_id: str, pub_id: str, proj: Path, ref_fa: Path, ref_gb: SeqRecord, out: Path):
    """Splice BAM-supported 5' tRNA-Phe, trim unsupported 3' CR1 tip, and annotate."""
    raw_fa = proj / f"results/02_mitgard_batrox_ref/{raw_id}/{raw_id}_mitogenome.fa"
    local_bam = proj / f"results/02_mitgard_batrox_ref/{raw_id}/mapped/{raw_id}_LOCAL_mapped_sorted.bam"
    ref_len = len(ref_gb.seq)

    # 1. Orientar ensamblaje crudo a hebra H y localizar anclaje exacto del inicio de 12S (r>=65)
    raw_seq = SeqIO.read(str(raw_fa), "fasta").seq
    aln0 = run_mm2(ref_fa, raw_fa)
    if aln0["is_rev"]:
        raw_seq = raw_seq.reverse_complement()
    tmp_ori = out / f".{pub_id}_tmp.fa"
    SeqIO.write(SeqRecord(Seq(str(raw_seq).upper()), id=pub_id, description=""), str(tmp_ori), "fasta")
    aln0 = run_mm2(ref_fa, tmp_ori)
    pairs0: List[Tuple[int, int]] = aln0["pairs"]  # type: ignore[assignment]
    anchor = next((p for p in pairs0 if p[0] >= 65), None)
    if anchor is None:
        sys.exit(f"[ERROR] Could not locate 12S anchor for {pub_id}")
    r_anchor, q_anchor = anchor

    # 2. Reemplazar quimera 5' con consenso Q20 (>=5x) del BAM y recortar punta 3' <5x
    bam_5p = bam_consensus_q20(local_bam, ref_fa, f"SRR31297167_Batrox_mtDNA:1-{r_anchor}", min_dp=5).lstrip("N")
    bam_3p = bam_consensus_q20(local_bam, ref_fa, f"SRR31297167_Batrox_mtDNA:{ref_len - 32}-{ref_len}", min_dp=5)
    trim_3p = len(bam_3p) - len(bam_3p.rstrip("N"))

    body_seq = str(raw_seq)[q_anchor:]
    if trim_3p > 0:
        body_seq = body_seq[:-trim_3p]
    curated_seq = (bam_5p + body_seq).upper()

    curated_fa = out / f"{pub_id}_curated.fa"
    SeqIO.write(SeqRecord(Seq(curated_seq), id=pub_id, description="Bothrops atrox curated mitogenome"), str(curated_fa), "fasta")
    tmp_ori.unlink(missing_ok=True)

    # 3. Reanotar con minimap2 -x asm20 --eqx sobre la secuencia curada
    aln = run_mm2(ref_fa, curated_fa)
    pairs: List[Tuple[int, int]] = aln["pairs"]  # type: ignore[assignment]
    r_coords = [p[0] for p in pairs]

    gb = SeqRecord(
        Seq(curated_seq), id=pub_id, name=pub_id,
        description=f"Bothrops atrox isolate {pub_id} mitochondrion, nearly complete genome",
        annotations={"molecule_type": "DNA", "topology": "linear", "organism": "Bothrops atrox"},
    )
    gb.features.append(SeqFeature(
        FeatureLocation(0, len(curated_seq), strand=1), type="source",
        qualifiers={"organism": ["Bothrops atrox"], "organelle": ["mitochondrion"], "isolate": [pub_id]},
    ))

    rows = []
    for feat in ref_gb.features:
        if feat.type not in KEEP_TYPES:
            continue
        lbl = next((feat.qualifiers[k][0] for k in ("gene", "product", "note") if k in feat.qualifiers), feat.type)
        r_len = len(feat.location)
        parts, m5, m3 = [], 0, 0
        for pt in feat.location.parts:
            res = project(r_coords, pairs, int(pt.start), int(pt.end))
            if res and res[1] > res[0]:
                parts.append(FeatureLocation(res[0], res[1], strand=pt.strand))
                m5 += res[2]
                m3 += res[3]
        if not parts:
            rows.append((pub_id, feat.type, lbl, r_len, 0, -r_len, "NA", "NA", 0, "MISSING"))
            continue

        loc = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        quals = {k: list(v) for k, v in feat.qualifiers.items() if k != "translation"}
        nf = SeqFeature(loc, type=feat.type, qualifiers=quals)
        sc, stc, nst, status = "NA", "NA", 0, "OK"

        if feat.type == "CDS":
            sc, stc, nst, status, prot = audit_pcg(nf.extract(gb.seq))
            # Ajuste automático si existe un codón de parada canónico dentro de los últimos 5 aa (ej. COX2 AGG en Ba_24h)
            if nst == 1 and "*" in prot[-5:] and isinstance(loc, FeatureLocation):
                cut_nt = (prot.index("*") + 1) * 3
                new_loc = (
                    FeatureLocation(int(loc.start), int(loc.start) + cut_nt, strand=1)
                    if loc.strand != -1
                    else FeatureLocation(int(loc.end) - cut_nt, int(loc.end), strand=-1)
                )
                nf = SeqFeature(new_loc, type="CDS", qualifiers=quals)
                sc, stc, nst, status, prot = audit_pcg(nf.extract(gb.seq))
                nf.qualifiers["note"] = [f"Terminates at canonical {stc} stop codon ({cut_nt} bp, {len(prot)} aa)"]
                loc = new_loc
            nf.qualifiers["transl_table"] = ["2"]
            nf.qualifiers["translation"] = [prot]

        if m5 or m3:
            tag = f"PARTIAL(5p:-{m5},3p:-{m3})"
            status = tag if status == "OK" else f"{status};{tag}"

        gb.features.append(nf)
        rows.append((pub_id, feat.type, lbl, r_len, len(loc), len(loc) - r_len, sc, stc, nst, status))

    SeqIO.write(gb, str(out / f"{pub_id}_curated.gb"), "genbank")
    print(f"[CURATED] {pub_id}: {len(curated_seq):,} bp | 5' BAM tRNA-Phe={len(bam_5p)}/{r_anchor} bp | 3' trimmed={trim_3p} bp | Ns={curated_seq.count('N')}")
    return rows


def main() -> None:
    proj = Path("/home/alex/projects/bothorps-atrox-mitogenomics-project")
    ref_fa = proj / "data/ref/SRR31297167_Batrox_clean.fa"
    ref_gb = SeqIO.read(str(proj / "SRR31297167_mito_complete.gb"), "genbank")
    out = proj / "results/03_annotation/04_batrox_ref_curated"
    out.mkdir(parents=True, exist_ok=True)

    all_rows = []
    for raw_id, pub_id in [("Ba1", "Ba_PM"), ("Ba2", "Ba_24h")]:
        all_rows.extend(curate_and_annotate(raw_id, pub_id, proj, ref_fa, ref_gb, out))

    tsv = out / "01_curated_feature_and_pcg_audit.tsv"
    with tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "type", "label", "ref_bp", "qry_bp", "diff_bp", "start", "stop", "int_stops", "status"])
        w.writerows(all_rows)

    print("\n=== CURATED AUDIT (ALL 13 PCGs + ANY DIFF/PARTIAL) ===")
    for r in all_rows:
        if r[1] == "CDS" or r[5] != 0 or r[9] != "OK":
            print(f"{r[0]:<7} {r[1]:<8} {r[2][:18]:<18} {r[3]:>5} {r[4]:>5} {r[5]:>+4} {r[6]:<4} {r[7]:<5} {r[8]:>2}  {r[9]}")


if __name__ == "__main__":
    main()
