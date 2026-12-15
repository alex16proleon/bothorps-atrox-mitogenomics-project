# Comparative Mitogenomics & Phylogenomics of *Bothrops atrox*

[![Genome](https://img.shields.io/badge/WGS_Reference-SRR31297167_(17%2C297_bp)-1B6B93)]()
[![Dataset](https://img.shields.io/badge/Phylogenomics-15_Mitogenomes_(13_PCGs_%2B_2_rRNAs)-2E8B57)]()
[![Selection](https://img.shields.io/badge/Selection-PAML_codeml_(M0%2FM7%2FM8%2FM8a)-C85A17)]()

End-to-end bioinformatic framework for assembling the complete *Bothrops atrox* WGS reference mitogenome (`SRR31297167`, `17,297 bp`, circular, `0 N`), curating Peruvian venom-gland RNA-seq assemblies (`Ba_PM` and `Ba_24h`), auditing public SRA accessions, inferring partitioned Maximum Likelihood phylogenies (`IQ-TREE`), quantifying concerted evolution of duplicated control regions (`CR1`/`CR2`), and modeling codon-level purifying selection (`PAML codeml`).

---

## 1. Key Scientific Findings

1. **Complete Conspecific Reference & RNA-Seq Benchmarking:** Assembling `SRR31297167` (`17,297 bp`, `37` genes + `CR1`/`CR2` + `O_L`, `0 N`) eliminates interspecific mapping bias observed when using *Bothrops jararaca* (`12S` loop leakage and `tRNA-Phe` collapse). Conspecific re-assembly of Peruvian ribodepleted RNA-seq libraries recovered `100%` of `tRNA-Phe` (`65/65 bp`, `275x`) in `Ba_24h` (`17,289 bp`) and `49/65 bp` in `Ba_PM` (`17,268 bp`), revealing a residual `8-24 bp` biological transcriptional drop-off at the `CR1(3')-tRNA-Phe(5')` junction.
2. **Public SRA Repository Auditing:** `SRR19582219` (`PRJNA843733`, labeled *B. atrox* in NCBI SRA) was identified via multilocus BLAST as *Bothrops* cf. *brazili* (`99.83%` `CYTB` `MN296435.1`; `100.00%` `ND4` `AF292635.1`) with severe `COX3` frameshifts (`20` gaps) and excluded from the `15`-taxon panel to prevent artificial inflation of intraspecific diversity.
3. **Amazonian Phylogeography & Phylogenomic Congruence:** Partitioned ML analyses of nucleotides (`13,825 bp`, `13 PCGs + 2 rRNAs`) and amino acids (`3,802 aa`, `13 PCGs`) achieve `100%` topological congruence across *Bothrops* (`99-100` `SH-aLRT/UFBoot`), resolving a deep East Amazonian (`Para`: `SRR13153638` + `SRR1953003`, `100/100`) vs. West Amazonian split (`100/100` NT) and a robust Peru-Acre subclade (`Ba_24h` + `SRR26825355`, `100/100`).
4. **Control Region Plasticity (`10` WGS) & GenBank tRNA Curation:** Across `6` *Bothrops* WGS genomes, mean intraparalogous `CR1-CR2` core identity (`99.09%`) far exceeds orthologous `CR1-CR1` identity (`90.08%`), confirming active concerted evolution. Structural variation concentrates in `CR1` (`392 bp` span vs. `69 bp` in `CR2`), including a `~311 bp` `3'-CSB` tandem duplication in the *neuwiedi* clade with asymmetric escape from gene conversion in *B. diporus* (`100.0%` proximal vs. `92.54%` distal copy). Auditing also uncovered an unannotated `tRNA-Pro` overlap in *B. diporus* (`98.2%`), a cryptic `tRNA-Phe` copy in *B. jararaca* (`92.5%`), a degraded `18 bp` `psi-trnP` relic in *B. pictus*, and anticodon-based misannotation of `trnR-UCG` as `trnH-TCG` in *Crotalus*.
5. **Purifying Selection, Strand Skew & Marker Power:** Maximum Likelihood codon modeling (`PAML codeml M0`, `F3x4`, `icode = 1`) confirms pervasive purifying selection across all `13` PCGs (`omega_M0 = 0.0236-0.3745`; `kappa = 4.74-23.16`; no site survives multiple-testing correction under `M8a vs M8`). All *Bothrops* display conserved strand-specific compositional asymmetry (`12` H-strand PCGs `AT+/GC-` vs. L-strand `ND6` `AT-/GC+`), driving `A/C`-ending codon preference (`RSCU`). Within *B. atrox*, `COX1` is the least variable PCG (`pi = 0.0213`), whereas `ND5` (`131` segregating sites), `CYTB` (`pi = 0.0322`), and `ND4` (`84` sites) offer the highest phylogeographic resolution.

---

## 2. Publication Figures & Manuscript Tables

### Manuscript Tables
- **Table 1 — Study Panel (`15` Mitogenomes + `SRR19582219` Exclusion):** [`CSV`](results/comparative_15mito/tables/Table1_Study_Panel_15_Mitogenomes.csv) | [`TSV`](results/comparative_15mito/tables/Table1_Study_Panel_15_Mitogenomes.tsv)
- **Table 2 — Complete Organization of *B. atrox* WGS (`SRR31297167`) vs. `Ba_24h` & `Ba_PM`:** [`CSV`](results/comparative_15mito/tables/Table2_Batrox_WGS_SRR31297167_Annotation.csv) | [`TSV`](results/comparative_15mito/tables/Table2_Batrox_WGS_SRR31297167_Annotation.tsv)

### Main Figures

#### Figure 0 — Circular Map of the Conspecific *B. atrox* WGS Reference (`SRR31297167`)
Includes `37` annotated genes, duplicated control regions (`CR1`/`CR2`, putative `O_H1`/`O_H2`), verified `O_L` in `WANCY`, `GC%` (`200 bp` window), and `GC-skew` tracks ([`PDF`](results/comparative_15mito/figures/Fig0_Circular_Map_Batrox_WGS_SRR31297167.pdf) | [`SVG`](results/comparative_15mito/figures/Fig0_Circular_Map_Batrox_WGS_SRR31297167.svg)).

![Circular mitogenome map of Bothrops atrox SRR31297167](results/comparative_15mito/figures/Fig0_Circular_Map_Batrox_WGS_SRR31297167.png)

#### Figure 1 — Partitioned ML Phylogenomics (`15` Mitogenomes) & `CR1`/`CR2` Architecture (`10` WGS)
[`PDF`](results/comparative_15mito/figures/Fig1_Phylogeny_and_CR_Architecture.pdf) | [`SVG`](results/comparative_15mito/figures/Fig1_Phylogeny_and_CR_Architecture.svg) | Supplementary AA Congruence Tree: [`FigS1 PDF`](results/comparative_15mito/figures/FigS1_Phylogeny_AA_Validation.pdf) · [`FigS1 PNG`](results/comparative_15mito/figures/FigS1_Phylogeny_AA_Validation.png)

![Partitioned ML phylogeny and control region architecture](results/comparative_15mito/figures/Fig1_Phylogeny_and_CR_Architecture.png)

#### Figure 2 — Sliding-Window (`200 bp`) & Per-Gene Nucleotide Diversity ($\pi$)
[`PDF`](results/comparative_15mito/figures/Fig2_Nucleotide_Diversity_Pi.pdf) | [`SVG`](results/comparative_15mito/figures/Fig2_Nucleotide_Diversity_Pi.svg)

![Sliding-window and per-gene nucleotide diversity](results/comparative_15mito/figures/Fig2_Nucleotide_Diversity_Pi.png)

#### Figure 3 — Purifying Selection (`PAML M0` vs. `NG86`), Strand Skew & `RSCU`
[`PDF`](results/comparative_15mito/figures/Fig3_Selection_Skew_and_RSCU.pdf) | [`SVG`](results/comparative_15mito/figures/Fig3_Selection_Skew_and_RSCU.svg)

![Selection pressure, strand skew, and RSCU](results/comparative_15mito/figures/Fig3_Selection_Skew_and_RSCU.png)

---

## 3. Repository Architecture

```text
bothorps-atrox-mitogenomics-project/
├── README.md                                  # Master documentation (auto-compiled via script 10)
├── envs/
│   └── phylo_env.yml                          # Portable Conda environment recipe (--no-builds)
├── src/
│   ├── comparative/
│   │   ├── 02_build_15mito_supermatrix.py     # Codon-guided PCGs + ClipKIT rRNAs + IQ-TREE inputs
│   │   ├── 03_comparative_metrics.py          # CR1/CR2 concerted evolution, pi, NG86, RSCU & skews
│   │   ├── 04_run_codeml_bothrops6sp.py       # PAML codeml (M0, M7 vs M8, F3x4, icode=1)
│   │   ├── 05_prep_tree_for_R.py              # Newick-to-table layout converter for ggplot2
│   │   ├── 06_plot_comparative_figures.R      # Publication figures Fig1, Fig2, and Fig3
│   │   ├── 08_build_tables_and_circular_map.py# Table 1-2, AA tree coords & Fig0 circular map
│   │   ├── 08b_plot_figS1_aa_tree.R           # Supplementary Figure S1 (AA ML tree)
│   │   └── 08c_verify_OL_and_patch_fig0.py    # WANCY O_L stem-loop verifier & Fig0 origin patcher
│   └── utils/
│       ├── 07_laptop_closeout.sh              # Deliverable audit & Conda YAML exporter
│       ├── 09_package_delivery_zip.sh         # Reviewer-ready ZIP packager (WinRAR compatible)
│       └── 10_build_github_readme.sh          # SSOT GitHub README compiler
└── results/
    ├── task2_wgs/05_annotation/               # Conspecific WGS reference (SRR31297167.fa/.gb/.bed)
    ├── 03_annotation/04_batrox_ref_curated/   # Curated Peruvian assemblies (Ba_PM & Ba_24h)
    └── comparative_15mito/
        ├── 15mito_13PCGs_*.{fa,partitions.nex}# Final NT (13,825 bp) and AA (3,802 aa) supermatrices
        ├── iqtree/                            # ML trees (.treefile) and model reports (.iqtree)
        ├── metrics/                           # Machine-readable comparative TSV tables (01..07)
        ├── tables/                            # Manuscript-ready Table 1 and Table 2 (.csv & .tsv)
        └── figures/                           # Vector/raster figures (Fig0, Fig1, Fig2, Fig3, FigS1)
```

---

## 4. Live Quantitative Summaries (SSOT)

### A. Concerted Evolution of Duplicated Control Regions (`CR1` vs. `CR2`, `10` WGS)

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

### B. Codon-Level Selection Analysis (`PAML codeml M0` & `M7 vs M8`, *Bothrops* `6` spp.)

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

## 5. Reproducibility Guide

```bash
# 1. Clone repository and recreate the isolated Conda environment
git clone https://github.com/alex16proleon/bothorps-atrox-mitogenomics-project.git
cd bothorps-atrox-mitogenomics-project
conda env create -f envs/phylo_env.yml
conda activate phylo_env

# 2. Run comparative phylogenomics, metrics, and PAML codeml selection models
python3 src/comparative/02_build_15mito_supermatrix.py
python3 src/comparative/03_comparative_metrics.py
python3 src/comparative/04_run_codeml_bothrops6sp.py

# 3. Generate publication figures (Fig0-Fig3, FigS1), manuscript tables, ZIP bundle, and README
python3 src/comparative/05_prep_tree_for_R.py
/usr/bin/Rscript src/comparative/06_plot_comparative_figures.R
python3 src/comparative/08_build_tables_and_circular_map.py
/usr/bin/Rscript src/comparative/08b_plot_figS1_aa_tree.R
./src/utils/09_package_delivery_zip.sh
./src/utils/10_build_github_readme.sh
```

---

## 6. Pending Pre-GenBank Workstation Check

- Audit read-level allele frequencies (`samtools mpileup`) on the original `Ba_24h` BAM for `COX2:680` (`AAG -> AGG` premature stop candidate) and `12S:888..901` before final NCBI GenBank submission.
