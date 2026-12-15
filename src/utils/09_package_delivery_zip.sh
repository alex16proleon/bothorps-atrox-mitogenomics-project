#!/usr/bin/env bash
# ==============================================================================
# Script Name: 09_package_delivery_zip.sh
# Description: Runs tables + circular map + FigS1, assembles a structured,
#              reviewer-ready delivery folder with an index file, and compresses
#              it as a standard .zip archive (100% compatible with WinRAR).
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
COMP_DIR="${REPO_ROOT}/results/comparative_15mito"
DELIV_BASE="${REPO_ROOT}/delivery"
PKG_NAME="Bothrops_atrox_Mitogenomics_Delivery"
PKG_DIR="${DELIV_BASE}/${PKG_NAME}"
ZIP_OUT="${DELIV_BASE}/${PKG_NAME}.zip"

# 1. Detectar automaticamente un interprete Python que tenga matplotlib + PIL
find_plot_python() {
    local cand
    for cand in \
        "$(command -v python3 || true)" \
        "/home/alex/miniconda3/envs/figuras_pub/bin/python" \
        "/home/alex/miniconda3/envs/phylo_env/bin/python" \
        "/home/alex/miniconda3/envs/mitocondria/bin/python" \
        "/home/alex/miniconda3/bin/python" \
        "/usr/bin/python3"; do
        if [[ -x "${cand}" ]] && "${cand}" -c "import matplotlib, PIL, numpy" 2>/dev/null; then
            printf "%s\n" "${cand}"
            return 0
        fi
    done
    # Si ninguno tiene matplotlib, usar python3 actual (generara tablas y arbol AA sin abortar)
    command -v python3
}

PLOT_PY="$(find_plot_python)"
printf "[STEP 1/3] Running Table 1, Table 2, AA tree prep & circular map via: %s\n" "${PLOT_PY}"
(
    cd "${REPO_ROOT}"
    "${PLOT_PY}" src/comparative/08_build_tables_and_circular_map.py
    /usr/bin/Rscript src/comparative/08b_plot_figS1_aa_tree.R
)

# 2. Armar estructura limpia y numerada de entrega para WinRAR / revisores
printf "[STEP 2/3] Staging organized delivery folders in %s...\n" "${PKG_DIR#${REPO_ROOT}/}"
rm -rf "${PKG_DIR}"
mkdir -p \
    "${PKG_DIR}/01_Main_Figures" \
    "${PKG_DIR}/02_Supplementary_Figures" \
    "${PKG_DIR}/03_Manuscript_Tables" \
    "${PKG_DIR}/04_Comparative_Metrics_TSV" \
    "${PKG_DIR}/05_Phylogenetic_Trees_Newick" \
    "${PKG_DIR}/06_Curated_Mitogenomes_GenBank"

# Copiar figuras principales (PDF + PNG + SVG; los TIF de 600 dpi quedan en results/ si los pide la revista)
for stem in \
    "Fig0_Circular_Map_Batrox_WGS_SRR31297167" \
    "Fig1_Phylogeny_and_CR_Architecture" \
    "Fig2_Nucleotide_Diversity_Pi" \
    "Fig3_Selection_Skew_and_RSCU"; do
    for ext in pdf png svg; do
        [[ -f "${COMP_DIR}/figures/${stem}.${ext}" ]] && cp "${COMP_DIR}/figures/${stem}.${ext}" "${PKG_DIR}/01_Main_Figures/"
    done
done

# Copiar figuras suplementarias (arbol AA + mapa de Ba_24h si existe)
for ext in pdf png svg; do
    [[ -f "${COMP_DIR}/figures/FigS1_Phylogeny_AA_Validation.${ext}" ]] && \
        cp "${COMP_DIR}/figures/FigS1_Phylogeny_AA_Validation.${ext}" "${PKG_DIR}/02_Supplementary_Figures/"
    [[ -f "${REPO_ROOT}/results/03_annotation/04_batrox_ref_curated/figures/Fig_Mitogenome_Ba_24h_Bothrops_atrox_EN.${ext}" ]] && \
        cp "${REPO_ROOT}/results/03_annotation/04_batrox_ref_curated/figures/Fig_Mitogenome_Ba_24h_Bothrops_atrox_EN.${ext}" \
           "${PKG_DIR}/02_Supplementary_Figures/"
done

# Copiar tablas de manuscrito, metricas, arboles y GenBanks curados
cp "${COMP_DIR}/tables/"Table*.{csv,tsv} "${PKG_DIR}/03_Manuscript_Tables/"
cp "${COMP_DIR}/metrics/"0[1-6]_*.tsv "${PKG_DIR}/04_Comparative_Metrics_TSV/"
cp "${COMP_DIR}/iqtree/15mito_nt_part.treefile" "${COMP_DIR}/iqtree/15mito_aa_part.treefile" "${PKG_DIR}/05_Phylogenetic_Trees_Newick/"
cp "${REPO_ROOT}/results/task2_wgs/05_annotation/SRR31297167_mito_complete.gb" "${PKG_DIR}/06_Curated_Mitogenomes_GenBank/"
cp "${REPO_ROOT}/results/03_annotation/04_batrox_ref_curated/Ba_24h_curated.gb" \
   "${REPO_ROOT}/results/03_annotation/04_batrox_ref_curated/Ba_PM_curated.gb" \
   "${PKG_DIR}/06_Curated_Mitogenomes_GenBank/"
cp "${REPO_ROOT}/README.md" "${PKG_DIR}/00_PROJECT_README.md"

cat << 'EOF' > "${PKG_DIR}/00_LEEME_INDICE.md"
# Paquete de Entrega — Mitogenómica Comparativa de Bothrops atrox

Contenido organizado (compatible con WinRAR / ZIP estándar):

- `01_Main_Figures/`:
  - `Fig0_Circular_Map_Batrox_WGS_SRR31297167`: Mapa circular del mitogenoma de referencia WGS (`17,297 pb`, circular, `0 N`).
  - `Fig1_Phylogeny_and_CR_Architecture`: Filogenia ML particionada (`13 PCGs + 2 ARNr`, `13,825 pb`) + longitudes de `CR1`/`CR2` y rearreglos de ARNt (`10` WGS).
  - `Fig2_Nucleotide_Diversity_Pi`: Diversidad nucleotídica (`pi`) por ventana deslizante (`200 pb`) y ranking de marcadores por gen.
  - `Fig3_Selection_Skew_and_RSCU`: Selección purificadora ML (`PAML codeml M0`), asimetría de hebra (`AT/GC-skew`) y uso de codones (`RSCU`).
- `02_Supplementary_Figures/`:
  - `FigS1_Phylogeny_AA_Validation`: Árbol ML en aminoácidos (`3,802 aa`) que confirma congruencia topológica dentro de *Bothrops*.
  - `Fig_Mitogenome_Ba_24h_Bothrops_atrox_EN`: Mapa circular del espécimen peruano `Ba_24h` (`RNA-seq`).
- `03_Manuscript_Tables/`:
  - `Table1_Study_Panel_15_Mitogenomes.{csv,tsv}`: Panel de 15 mitogenomas (y nota sobre exclusión de `SRR19582219`).
  - `Table2_Batrox_WGS_SRR31297167_Annotation.{csv,tsv}`: Organización completa de los 37 genes + `CR1`/`CR2` comparada con `Ba_24h` y `Ba_PM`.
- `04_Comparative_Metrics_TSV/`: Tablas fuente (`01` a `06`) de evolución concertada, `pi`, `RSCU`, `skew` y `PAML codeml`.
- `05_Phylogenetic_Trees_Newick/`: Árboles Newick de `IQ-TREE` (`NT` y `AA`).
- `06_Curated_Mitogenomes_GenBank/`: Archivos `.gb` curados de `SRR31297167`, `Ba_24h` y `Ba_PM`.

Repositorio reproducible en GitHub:
https://github.com/alex16proleon/bothorps-atrox-mitogenomics-project
EOF

# 3. Comprimir en .zip usando Python zipfile (cero dependencias externas, 100% compatible con WinRAR)
printf "[STEP 3/3] Creating WinRAR-compatible archive: %s\n" "${ZIP_OUT#${REPO_ROOT}/}"
rm -f "${ZIP_OUT}"
python3 -c '
import sys, zipfile
from pathlib import Path
src, out = Path(sys.argv[1]), Path(sys.argv[2])
with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
    for p in sorted(src.rglob("*")):
        if p.is_file():
            zf.write(p, p.relative_to(src.parent))
' "${PKG_DIR}" "${ZIP_OUT}"

ls -lh "${ZIP_OUT}"
printf "[DONE] Ready to send: %s\n" "${ZIP_OUT#${REPO_ROOT}/}"
