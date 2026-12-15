#!/usr/bin/env bash
# ==============================================================================
# Script Name: 07_laptop_closeout.sh
# Description: Modular closeout pipeline for laptop tasks (Tasks 1-3):
#              1) Audits upstream trees and comparative TSVs,
#              2) Renders missing R publication figures (Fig1-Fig3),
#              3) Exports portable Conda environment YAML (--no-builds),
#              4) Compiles master README.md directly from live TSVs (SSOT),
#              5) Hardens .gitignore and checks for unignored files over 50 MB.
# ==============================================================================

# Modo estricto: detiene el script ante cualquier error (-e), variable sin definir (-u)
# o fallo oculto dentro de un pipe (-o pipefail). LC_ALL=C fija el punto decimal.
set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

# Rutas principales calculadas dinámicamente desde la ubicación del script
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
COMP_DIR="${REPO_ROOT}/results/comparative_15mito"
MET_DIR="${COMP_DIR}/metrics"
FIG_DIR="${COMP_DIR}/figures"
TREE_DIR="${COMP_DIR}/iqtree"
ENVS_DIR="${REPO_ROOT}/envs"
README_FILE="${REPO_ROOT}/README.md"
GITIGNORE_FILE="${REPO_ROOT}/.gitignore"

# Delimitador Markdown (3 backticks) generado en octal para evitar colisiones al copiar
FENCE="$(printf '\140\140\140')"

# Registro global de archivos temporales para limpieza automática al salir
declare -a TMP_FILES=()
cleanup() {
    if (( ${#TMP_FILES[@]} > 0 )); then
        rm -f "${TMP_FILES[@]}"
    fi
}
trap cleanup EXIT

# ------------------------------------------------------------------------------
# FUNCIÓN AUXILIAR: Convierte cualquier TSV a tabla Markdown en streaming (O(1) RAM)
# ------------------------------------------------------------------------------
tsv_to_md() {
    local tsv_path="$1"
    awk '
        BEGIN { FS = "\t" }
        NR == 1 {
            printf "|"
            for (i = 1; i <= NF; i++) printf " %s |", $i
            printf "\n|"
            for (i = 1; i <= NF; i++) printf (i == 1) ? " :--- |" : " :---: |"
            printf "\n"
            next
        }
        {
            printf "|"
            for (i = 1; i <= NF; i++) printf " %s |", $i
            printf "\n"
        }
    ' "${tsv_path}"
}

# ------------------------------------------------------------------------------
# PASO 1: Auditar que los 8 entregables analíticos base existen y no están vacíos
# ------------------------------------------------------------------------------
step1_check_deliverables() {
    printf "[STEP 1/5] Checking core phylogenomic trees and comparative TSVs...\n"
    local required=(
        "${TREE_DIR}/15mito_nt_part.treefile"
        "${TREE_DIR}/15mito_aa_part.treefile"
        "${MET_DIR}/01_CR1_vs_CR2_concerted_evolution.tsv"
        "${MET_DIR}/02_per_gene_pi_and_dNdS.tsv"
        "${MET_DIR}/03_sliding_window_pi_w200_s25.tsv"
        "${MET_DIR}/04_RSCU_Bothrops6sp.tsv"
        "${MET_DIR}/05_strand_skew_Bothrops6sp.tsv"
        "${MET_DIR}/06_codeml_M0_M7M8_Bothrops6sp.tsv"
    )
    local missing=0
    local f
    for f in "${required[@]}"; do
        if [[ ! -s "${f}" ]]; then
            printf "  [MISSING] %s\n" "${f#${REPO_ROOT}/}" >&2
            missing=$(( missing + 1 ))
        fi
    done

    if (( missing > 0 )); then
        printf "[ABORT] %d required file(s) missing. Run scripts 02-04 first.\n" "${missing}" >&2
        exit 1
    fi
    printf "  [OK] All 8 core trees and TSV tables verified.\n"
}

# ------------------------------------------------------------------------------
# PASO 2 (TAREA 1): Renderizar Fig1, Fig2 y Fig3 solo si falta algún PDF o PNG
# ------------------------------------------------------------------------------
step2_render_figures() {
    printf "[STEP 2/5] Verifying publication figures (Fig1-Fig3)...\n"
    mkdir -p "${FIG_DIR}"

    local stems=(
        "Fig1_Phylogeny_and_CR_Architecture"
        "Fig2_Nucleotide_Diversity_Pi"
        "Fig3_Selection_Skew_and_RSCU"
    )
    local need_render=0
    local s
    for s in "${stems[@]}"; do
        if [[ ! -s "${FIG_DIR}/${s}.pdf" || ! -s "${FIG_DIR}/${s}.png" ]]; then
            need_render=1
            break
        fi
    done

    if (( need_render == 0 )); then
        printf "  [OK] All 3 figures (PDF/PNG) already exist in results/comparative_15mito/figures/.\n"
        return 0
    fi

    # Validar antes de ejecutar que los scripts 05 y 06 fueron guardados en disco
    local prep_py="${REPO_ROOT}/src/comparative/05_prep_tree_for_R.py"
    local plot_r="${REPO_ROOT}/src/comparative/06_plot_comparative_figures.R"
    if [[ ! -s "${prep_py}" || ! -s "${plot_r}" ]]; then
        printf "  [ERROR] Missing plotting scripts:\n" >&2
        [[ ! -s "${prep_py}" ]] && printf "    - %s\n" "${prep_py#${REPO_ROOT}/}" >&2
        [[ ! -s "${plot_r}" ]] && printf "    - %s\n" "${plot_r#${REPO_ROOT}/}" >&2
        printf "  Save scripts 05 and 06 first, then re-run this script.\n" >&2
        exit 1
    fi

    printf "  [RUN] Rendering tree geometry and R publication plots...\n"
    (
        cd "${REPO_ROOT}"
        python3 src/comparative/05_prep_tree_for_R.py
        /usr/bin/Rscript src/comparative/06_plot_comparative_figures.R
    )
    printf "  [SUCCESS] Figures generated in results/comparative_15mito/figures/.\n"
}

# ------------------------------------------------------------------------------
# PASO 3 (TAREA 2A): Exportar entorno Conda portable (sin builds ni ruta local)
# ------------------------------------------------------------------------------
step3_export_conda_env() {
    printf "[STEP 3/5] Exporting portable Conda environment YAML...\n"
    mkdir -p "${ENVS_DIR}"

    if ! command -v conda &> /dev/null; then
        printf "  [WARN] 'conda' command not found in PATH; skipping export.\n" >&2
        return 0
    fi

    local env_list
    env_list="$(conda env list | awk '!/^#/ && NF > 0 {print $1}')"
    local env_name tmp_yml
    for env_name in "phylo_env" "mitocondria" "mito_annot"; do
        if printf "%s\n" "${env_list}" | grep -qxF "${env_name}"; then
            tmp_yml="$(mktemp "${ENVS_DIR}/.${env_name}.XXXXXX.tmp")"
            TMP_FILES+=("${tmp_yml}")
            conda env export -n "${env_name}" --no-builds \
                | grep -v "^prefix: " > "${tmp_yml}"
            chmod 644 "${tmp_yml}"
            mv "${tmp_yml}" "${ENVS_DIR}/${env_name}.yml"
            printf "  [SUCCESS] Saved envs/%s.yml\n" "${env_name}"
        fi
    done
}

# ------------------------------------------------------------------------------
# PASO 4 (TAREA 2B): Compilar README.md desde los TSV reales (Single Source of Truth)
# ------------------------------------------------------------------------------
step4_compile_readme() {
    printf "[STEP 4/5] Compiling README.md from live comparative TSV tables...\n"
    local tmp_readme
    tmp_readme="$(mktemp "${REPO_ROOT}/.README.XXXXXX.tmp")"
    TMP_FILES+=("${tmp_readme}")

    {
cat << 'EOF'
# Comparative Mitogenomics & Phylogenomics of *Bothrops atrox*

Complete WGS reference assembly (`SRR31297167`, `17,297 bp`, circular, `0 N`), conspecific RNA-seq curation of Peruvian venom-gland specimens (`Ba_PM` and `Ba_24h`), public SRA taxonomic auditing, partitioned Maximum Likelihood phylogenomics (`15` mitogenomes), concerted evolution of duplicated control regions (`10` WGS), and codon-level selection modeling (`PAML codeml`).

---

## 1. Repository Structure

EOF
        printf '%s\n' "${FENCE}text"
cat << 'EOF'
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
EOF
        printf '%s\n' "${FENCE}"

cat << 'EOF'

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

EOF
        tsv_to_md "${MET_DIR}/01_CR1_vs_CR2_concerted_evolution.tsv"

cat << 'EOF'

### B. Codon-Level Selection (`PAML codeml M0` & `M7 vs M8`, *Bothrops* `6` spp.)

EOF
        tsv_to_md "${MET_DIR}/06_codeml_M0_M7M8_Bothrops6sp.tsv"

cat << 'EOF'

---

## 4. Reproducibility Workflow

EOF
        printf '%s\n' "${FENCE}bash"
cat << 'EOF'
conda env create -f envs/phylo_env.yml
conda activate phylo_env

python3 src/comparative/02_build_15mito_supermatrix.py
python3 src/comparative/03_comparative_metrics.py
python3 src/comparative/04_run_codeml_bothrops6sp.py
./src/utils/07_laptop_closeout.sh
EOF
        printf '%s\n' "${FENCE}"

cat << 'EOF'

---

## 5. Pending Pre-GenBank QC (Workstation)

- Verify read-level allele frequencies via `samtools mpileup` on the original `Ba_24h` BAM at `COX2:680` (`AAG -> AGG` premature stop candidate) and `12S:888..901` prior to NCBI GenBank submission.
EOF
    } > "${tmp_readme}"

    chmod 644 "${tmp_readme}"
    mv "${tmp_readme}" "${README_FILE}"
    printf "  [SUCCESS] README.md compiled atomically.\n"
}

# ------------------------------------------------------------------------------
# PASO 5 (TAREA 2C): Blindar .gitignore y detectar archivos pesados (>50 MB)
# ------------------------------------------------------------------------------
step5_harden_gitignore() {
    printf "[STEP 5/5] Hardening .gitignore and auditing files over 50 MB...\n"

    local rules=(
        "# Sequencing reads, alignments, and heavy print TIFFs"
        "*.fastq" "*.fastq.gz" "*.fq" "*.fq.gz"
        "*.bam" "*.bam.bai" "*.sam"
        "*.tif" "*.tiff"
        "*.tmp" ".*.tmp"
        "__pycache__/" "*.pyc" ".Rhistory" "**/.Rhistory"
    )
    local r
    for r in "${rules[@]}"; do
        if ! grep -qxF "${r}" "${GITIGNORE_FILE}" 2>/dev/null; then
            printf "%s\n" "${r}" >> "${GITIGNORE_FILE}"
        fi
    done

    local large_files
    large_files="$(
        cd "${REPO_ROOT}"
        find . -path ./.git -prune -o -type f -size +50M -print \
            | sed 's|^\./||' || true
    )"

    if [[ -z "${large_files}" ]]; then
        printf "  [OK] Zero files over 50 MB found in repository.\n"
        return 0
    fi

    if [[ -d "${REPO_ROOT}/.git" ]]; then
        local unignored
        # Proteger git check-ignore con '|| true': devuelve codigo 1 si nada esta ignorado
        unignored="$(
            cd "${REPO_ROOT}"
            printf "%s\n" "${large_files}" \
                | { git check-ignore --stdin --verbose --non-matching || true; } \
                | awk -F'\t' '$1 == "::" {print $2}'
        )"
        if [[ -n "${unignored}" ]]; then
            printf "  [WARN] Unignored files over 50 MB detected (add to .gitignore before push):\n%s\n" "${unignored}" >&2
        else
            printf "  [OK] All files over 50 MB are safely excluded by .gitignore.\n"
        fi
    else
        printf "  [INFO] Git not initialized yet. Large files found (check .gitignore rules):\n%s\n" "${large_files}"
    fi
}

main() {
    step1_check_deliverables
    step2_render_figures
    step3_export_conda_env
    step4_compile_readme
    step5_harden_gitignore
    printf "\n[DONE] Laptop closeout (Tasks 1 & 2) finished cleanly. Inspect PNGs and run Git commit (Task 3).\n"
}

main "$@"
