# Comparative Mitogenomics & Phylogenomics of *Bothrops atrox*

Complete WGS reference assembly (`SRR31297167`, `17,297 bp`, circular, `0 N`), conspecific RNA-seq curation of Peruvian venom-gland specimens (`Ba_PM` and `Ba_24h`), public SRA taxonomic auditing, partitioned Maximum Likelihood phylogenomics (`15` mitogenomes), concerted evolution of duplicated control regions (`10` WGS), and codon-level selection modeling (`PAML codeml`).

---

## 1. Repository Structure

```text
bothorps-atrox-mitogenomics-project/
├── envs/                                      # Portable Conda YAML recipes (phylo_env.yml)
├── data/                                      # Reference GenBank files & comparative mitogenomes
├── src/
│   ├── comparative/                           # 02_build_15mito_supermatrix.py .. 06_plot_comparative_figures.R
│   └── utils/                                 # 07_laptop_closeout.sh (validator & SSOT README compiler)
└── results/
    ├── task2_wgs/05_annotation/               # Conspecific WGS reference (SRR31297167_mito_complete.gb)
    ├── 03_annotation/04_batrox_ref_curated/   # Curated Peruvian RNA-seq assemblies (Ba_PM & Ba_24h)
    └── comparative_15mito/
        ├── alignments/                        # Codon-guided 13 PCGs + ClipKIT 12S/16S alignments
        ├── iqtree/                            # Partitioned NT (13,825 bp) and AA (3,802 aa) ML trees
        ├── codeml_bothrops6sp/                # PAML M0, M7, M8, and M8a outputs
        ├── metrics/                           # Machine-readable Tidy Data TSV tables (01..07)
        └── figures/                           # Publication figures (Fig1..Fig3 in PDF/SVG/PNG)
```

---

## 2. Validated Findings

1. **Conspecific WGS Reference & RNA-Seq Curation:** `SRR31297167` (`17,297 bp`, `0 N`) eliminates interspecific mapping bias observed against *B. jararaca* (`12S` loop leakage and `tRNA-Phe` collapse). Conspecific re-assembly recovered `100%` of `tRNA-Phe` (`65/65 bp`, `275x`) in `Ba_24h` (`17,289 bp`, `0 N`) and `49/65 bp` in `Ba_PM` (`17,268 bp`, `0 N`), leaving an `8-24 bp` biological transcriptional drop-off at the `CR1(3')-tRNA-Phe(5')` junction.
2. **SRA Repository Auditing:** `SRR19582219` (`PRJNA843733`, labeled *B. atrox* in NCBI SRA) was excluded after multilocus assignment to *Bothrops* cf. *brazili* (`99.83%` `CYTB` `MN296435.1`; `100.00%` `ND4` `AF292635.1`) and severe `COX3` frameshifts (`20` gaps).
3. **Partitioned ML Phylogenomics (`15` Mitogenomes):** Full NT vs. AA congruence across *Bothrops* (`99-100` `SH-aLRT/UFBoot`), resolving East Amazonian (`Para`: `SRR13153638` + `SRR1953003`, `100/100`) vs. West Amazonian lineages (`100/100` NT) and a strongly supported Peru-Acre subclade (`Ba_24h` + `SRR26825355`, `100/100`).
4. **Control Region Evolution (`10` WGS) & tRNA Auditing:** Mean intraparalogous `CR1-CR2` core identity is `99.09%` vs. `90.08%` orthologous `CR1-CR1` across *Bothrops* (`6` WGS). Structural plasticity concentrates in `CR1` (`392 bp` span vs. `69 bp` in `CR2`), including a `~311 bp` `3'-CSB` tandem duplication in the *neuwiedi* clade with asymmetric escape from gene conversion in *B. diporus* (`100.0%` proximal vs. `92.54%` distal copy), an unannotated `tRNA-Pro` overlap in *B. diporus* (`98.2%`), a cryptic `tRNA-Phe` in *B. jararaca* (`92.5%`), an `18 bp` `psi-trnP` relic in *B. pictus*, and anticodon-based misannotation of `trnR-UCG` as `trnH-TCG` in *Crotalus*.
5. **Selection & Marker Power (`PAML codeml` & `pi`):** Strong purifying selection governs all `13` PCGs (`omega_M0 = 0.0236-0.3745`; `kappa = 4.74-23.16`; no site survives multiple-testing correction under `M8a vs M8`). Within *B. atrox*, `COX1` is the least informative PCG (`pi = 0.0213`), whereas `ND5` (`131` segregating sites), `CYTB` (`pi = 0.0322`), and `ND4` (`84` sites) maximize phylogeographic resolution.

---

## 3. Summary Tables (Auto-Generated from Live TSVs)

### A. Concerted Evolution (`CR1` vs. `CR2`, `10` WGS)

| Taxon | CR1_bp | CR2_bp | Delta_CR1_CR2 | Core_pid_pct | Global_pid_pct | Aligned_bp | Indel_bp | MaxExactBlock_bp | CR1_flanks | CR2_flanks |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| B_atrox_SRR31297167 | 1063 | 1094 | -31 | 98.58 | 95.26 | 1060 | 37 | 962 | tRNA-Thr..tRNA-Phe | tRNA-Pro..tRNA-Leu |
| Bothrops_jararaca | 1053 | 1025 | 28 | 99.51 | 96.87 | 1025 | 28 | 978 | tRNA-Thr..tRNA-Phe | tRNA-Pro..tRNA-Leu |
| Bothrops_insularis | 1053 | 1025 | 28 | 99.51 | 96.87 | 1025 | 28 | 978 | tRNA-Thr..tRNA-Phe | tRNA-Pro..tRNA-Leu |
| Bothrops_diporus | 1445 | 1057 | 388 | 98.96 | 72.39 | 1057 | 388 | 715 | trnT..trnF | trnP..trnL |
| Bothrops_pubescens | 1413 | 1083 | 330 | 97.97 | 75.09 | 1083 | 330 | 963 | trnP..trnF | trnP..trnL |
| Bothrops_pictus | 1104 | 1089 | 15 | 100.00 | 98.64 | 1089 | 15 | 1089 | tRNA-Thr..tRNA-Phe | tRNA-Pro..tRNA-Leu |
| Crotalus_adamanteus | 1065 | 1026 | 39 | 99.71 | 95.87 | 1025 | 41 | 997 | trnT-UGU..trnF-GAA | trnP-UGG..trnL-UAA |
| Crotalus_horridus | 1040 | 1025 | 15 | 98.24 | 96.83 | 1025 | 15 | 380 | trnT-UGU..trnF-GAA | trnP-UGG..trnL-UAA |
| Lachesis_muta | 1035 | 1014 | 21 | 99.80 | 97.78 | 1014 | 21 | 1010 | tRNA-Thr..tRNA-Phe | tRNA-Pro..tRNA-Leu |
| Boa_constrictor | 1878 | 1754 | 124 | 99.60 | 93.02 | 1754 | 124 | 1003 | tRNA-Pro..tRNA-Phe | tRNA-Ile..tRNA-Leu |

### B. Codon-Level Selection (`PAML codeml M0` & `M7 vs M8`, *Bothrops* `6` spp.)

| Gene | Codons | w_NG86 | w_M0 | kappa_M0 | TreeLen_dN | TreeLen_dS | lnL_M0 | lnL_M7 | lnL_M8 | LRT_M7vM8 | pval_M7vM8 | BEB_gt95 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ND1 | 320 | 0.057744 | 0.028530 | 8.5726 | 0.0649 | 2.2739 | -2265.4966 | -2253.9676 | -2253.9684 | 0.0000 | 1.000000 | - |
| ND2 | 343 | 0.124727 | 0.072430 | 9.7663 | 0.1299 | 1.7929 | -2504.2140 | -2501.9057 | -2501.2567 | 1.2981 | 0.522548 | - |
| COX1 | 533 | 0.027094 | 0.023690 | 6.8544 | 0.0322 | 1.3596 | -3562.0459 | -3553.8632 | -3550.4303 | 6.8658 | 0.032293 | - |
| COX2 | 228 | 0.031770 | 0.023620 | 17.0120 | 0.0435 | 1.8416 | -1499.6119 | -1493.9044 | -1492.9171 | 1.9745 | 0.372608 | - |
| ATP8 | 54 | 0.325290 | 0.374450 | 4.7362 | 0.3812 | 1.0180 | -472.7697 | -469.0667 | -468.5491 | 1.0351 | 0.595977 | - |
| ATP6 | 226 | 0.135043 | 0.099300 | 8.2685 | 0.1321 | 1.3305 | -1702.4596 | -1699.4960 | -1698.5278 | 1.9364 | 0.379775 | - |
| COX3 | 261 | 0.056613 | 0.035470 | 11.4985 | 0.0500 | 1.4097 | -1712.4913 | -1703.5866 | -1703.5872 | 0.0000 | 1.000000 | - |
| ND3 | 114 | 0.073020 | 0.038690 | 23.1636 | 0.0933 | 2.4129 | -783.2882 | -780.9788 | -780.9793 | 0.0000 | 1.000000 | - |
| ND4L | 96 | 0.082863 | 0.078480 | 20.2763 | 0.1004 | 1.2794 | -681.4469 | -680.3614 | -679.7781 | 1.1666 | 0.558056 | - |
| ND4 | 445 | 0.058388 | 0.043380 | 9.1476 | 0.0718 | 1.6552 | -3164.0047 | -3153.9322 | -3153.9325 | 0.0000 | 1.000000 | - |
| ND5 | 592 | 0.105035 | 0.080130 | 9.7034 | 0.1334 | 1.6647 | -4434.5704 | -4411.7106 | -4402.9331 | 17.5550 | 0.000154 | T24(0.980) |
| ND6 | 173 | 0.150259 | 0.135500 | 13.4795 | 0.2053 | 1.5150 | -1340.0584 | -1327.7951 | -1327.7951 | 0.0000 | 1.000000 | - |
| CYTB | 371 | 0.061185 | 0.047570 | 7.6416 | 0.0723 | 1.5192 | -2597.7284 | -2591.6379 | -2591.2144 | 0.8469 | 0.654797 | - |

---

## 4. Reproducibility Workflow

```bash
conda env create -f envs/phylo_env.yml
conda activate phylo_env

python3 src/comparative/02_build_15mito_supermatrix.py
python3 src/comparative/03_comparative_metrics.py
python3 src/comparative/04_run_codeml_bothrops6sp.py
./src/utils/07_laptop_closeout.sh
```

---

## 5. Pending Pre-GenBank QC (Workstation)

- Verify read-level allele frequencies via `samtools mpileup` on the original `Ba_24h` BAM at `COX2:680` (`AAG -> AGG` premature stop candidate) and `12S:888..901` prior to NCBI GenBank submission.
