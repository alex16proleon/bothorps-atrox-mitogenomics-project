#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
})

met_dir <- "results/comparative_15mito/metrics"
fig_dir <- "results/comparative_15mito/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

save_pub <- function(draw_fn, stem, w, h) {
  pdf(file.path(fig_dir, paste0(stem, ".pdf")), width = w, height = h, useDingbats = FALSE)
  draw_fn(); dev.off()
  png(file.path(fig_dir, paste0(stem, ".png")), width = w, height = h, units = "in", res = 300)
  draw_fn(); dev.off()
  tiff(file.path(fig_dir, paste0(stem, ".tif")), width = w, height = h, units = "in", res = 600, compression = "lzw")
  draw_fn(); dev.off()
  tryCatch({
    svg(file.path(fig_dir, paste0(stem, ".svg")), width = w, height = h)
    draw_fn(); dev.off()
  }, error = function(e) NULL)
  cat("[OK] Exported:", file.path(fig_dir, paste0(stem, ".{pdf,png,tif,svg}\n")))
}

theme_pub <- function(base_size = 9.5) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.45, colour = "grey20"),
      axis.ticks = element_line(linewidth = 0.4, colour = "grey20"),
      axis.text = element_text(colour = "grey15"),
      axis.title = element_text(face = "bold", colour = "grey10"),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      legend.background = element_blank(),
      legend.key.size = unit(0.38, "cm"),
      strip.background = element_rect(fill = "grey94", colour = NA),
      strip.text = element_text(face = "bold")
    )
}

# =============================================================================
# FIGURA 1: FILOGENIA ML (15 MITOGENOMAS) + ARQUITECTURA CR1/CR2 (10 WGS)
# =============================================================================
edges <- read.delim(file.path(met_dir, "07_tree_edges.tsv"), stringsAsFactors = FALSE)
nodes <- read.delim(file.path(met_dir, "07_tree_nodes.tsv"), stringsAsFactors = FALSE)
cr_df <- read.delim(file.path(met_dir, "01_CR1_vs_CR2_concerted_evolution.tsv"), stringsAsFactors = FALSE)

tip_meta <- data.frame(
  label = c(
    "B_atrox_SRR31297167", "B_atrox_Ba_PM", "B_atrox_Ba_24h", "B_atrox_SRR26825355",
    "B_atrox_SRR13153638", "B_atrox_SRR1953003", "Bothrops_jararaca", "Bothrops_insularis",
    "Bothrops_diporus", "Bothrops_pubescens", "Bothrops_pictus", "Lachesis_muta",
    "Crotalus_adamanteus", "Crotalus_horridus", "Boa_constrictor"
  ),
  display = c(
    "B. atrox (SRR31297167, WGS ref.)",
    "B. atrox (Ba_PM, Peru, RNA-seq)",
    "B. atrox (Ba_24h, Peru, RNA-seq)",
    "B. atrox (SRR26825355, Acre, RNA-seq)",
    "B. atrox (SRR13153638, RNA-seq)",
    "B. atrox (SRR1953003, Para, RNA-seq)",
    "Bothrops jararaca (NC_030760)",
    "Bothrops insularis (PX647012)",
    "Bothrops diporus (NC_039649)",
    "Bothrops pubescens (NC_039648)",
    "Bothrops pictus (CM177830)",
    "Lachesis muta (NC_081003)",
    "Crotalus adamanteus (NC_041524)",
    "Crotalus horridus (HM641837)",
    "Boa constrictor (NC_007398)"
  ),
  clade = c(
    rep("B. atrox (Amazonian)", 6),
    rep("jararaca clade", 2),
    rep("neuwiedi clade", 2),
    "B. pictus (basal)",
    rep("Crotalinae outgroups", 3),
    "Boidae outgroup"
  ),
  source = c("WGS", rep("RNA-seq", 5), rep("WGS", 9)),
  struct_note = c(
    "CR2 > CR1 (-31 bp)",
    "", "", "", "", "",
    "trnF dup. (+300 bp)",
    "trnF dup. (+234 bp)",
    "trnP dup. + 3'-CSB tandem",
    "trnP dup. + 3'-CSB tandem*",
    "Degraded psi-trnP relic",
    "Canonical Crotalinae",
    "Canonical (trnH-TCG = Arg)",
    "Canonical (trnH-TCG = Arg)",
    "Ancestral Pro..CR1..Phe"
  ),
  stringsAsFactors = FALSE
)

tips_df <- nodes %>%
  filter(is_tip == 1) %>%
  left_join(tip_meta, by = "label")

# Solo marcar en rojo soportes realmente débiles (UFBoot < 85); 95.8/94 es robusto
int_df <- nodes %>%
  filter(is_tip == 0, label != "", label != "root") %>%
  mutate(
    ufboot = as.numeric(sub(".*/", "", label)),
    strong = ufboot >= 85
  )

clade_cols <- c(
  "B. atrox (Amazonian)" = "#1B6B93",
  "jararaca clade"       = "#2E8B57",
  "neuwiedi clade"       = "#C85A17",
  "B. pictus (basal)"    = "#7E57C2",
  "Crotalinae outgroups" = "#546E7A",
  "Boidae outgroup"      = "#78909C"
)

# Panel 1A: misma base theme_pub() y rango Y que Panel 1B para alinear filas con ggplotGrob()
p1a <- ggplot() +
  annotate("rect", xmin = -0.01, xmax = 0.63, ymin = 9.55, ymax = 15.45, fill = "#1B6B93", alpha = 0.06) +
  annotate("rect", xmin = -0.01, xmax = 0.63, ymin = 7.55, ymax = 9.45,  fill = "#2E8B57", alpha = 0.07) +
  annotate("rect", xmin = -0.01, xmax = 0.63, ymin = 5.55, ymax = 7.45,  fill = "#C85A17", alpha = 0.07) +
  annotate("rect", xmin = -0.01, xmax = 0.63, ymin = 4.55, ymax = 5.45,  fill = "#7E57C2", alpha = 0.07) +
  geom_segment(data = edges, aes(x = x, xend = xend, y = y, yend = yend, linetype = factor(truncated)),
               linewidth = 0.55, colour = "grey20", show.legend = FALSE) +
  scale_linetype_manual(values = c("0" = "solid", "1" = "dashed")) +
  annotate("text", x = 0.16, y = 1.0, label = "//", fontface = "bold", size = 3.5, colour = "grey20") +
  annotate("text", x = 0.16, y = 1.38, label = "1.11 subst/site", size = 2.4, colour = "grey35", fontface = "italic") +
  geom_point(data = tips_df, aes(x = x, y = y, colour = clade, shape = source), size = 2.3) +
  scale_colour_manual(values = clade_cols, name = "Lineage") +
  scale_shape_manual(values = c("WGS" = 16, "RNA-seq" = 1), name = "Assembly") +
  geom_text(data = tips_df, aes(
    x = x + 0.010, y = y, label = display,
    fontface = ifelse(label %in% c("B_atrox_SRR31297167", "B_atrox_Ba_24h", "B_atrox_Ba_PM"), "bold.italic", "italic")
  ), hjust = 0, size = 2.75, colour = "grey10") +
  # Halo blanco translúcido en soportes para evitar choques con ramas verticales cortas
  geom_label(
    data = int_df,
    aes(x = x - 0.005, y = y + 0.30, label = label),
    hjust = 1, size = 2.1, fontface = "bold",
    colour = ifelse(int_df$strong, "grey15", "#B71C1C"),
    fill = alpha("white", 0.78), label.size = 0, label.padding = unit(0.06, "lines")
  ) +
  annotate("segment", x = 0.02, xend = 0.07, y = 0.38, yend = 0.38, linewidth = 0.65, colour = "grey15") +
  annotate("text", x = 0.045, y = 0.08, label = "0.05 subst/site", size = 2.5, colour = "grey15") +
  scale_y_continuous(limits = c(0, 15.7), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 0.62), ylim = c(0, 15.7), clip = "off") +
  labs(title = "A. Partitioned ML mitogenomic phylogeny (13 PCGs + 2 rRNAs, 13,825 bp)", x = " ") +
  theme_pub(9.5) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title.y = element_blank(),
    axis.title.x = element_text(colour = "white"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7.5),
    legend.title = element_text(size = 8, face = "bold"),
    plot.margin = margin(8, 4, 8, 8)
  ) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 1))

cr_aligned <- tips_df %>%
  select(label, y, source, struct_note) %>%
  left_join(cr_df, by = c("label" = "Taxon"))

cr_bars <- cr_aligned %>%
  filter(!is.na(CR1_bp)) %>%
  select(label, y, CR1_bp, CR2_bp) %>%
  pivot_longer(cols = c(CR1_bp, CR2_bp), names_to = "Region", values_to = "Length") %>%
  mutate(
    Region = ifelse(Region == "CR1_bp", "CR1 (3' of CYTB/trnT)", "CR2 (between trnP & trnL)"),
    y_off  = ifelse(grepl("^CR1", Region), y + 0.18, y - 0.18)
  )

cr_ann <- cr_aligned %>%
  filter(!is.na(CR1_bp)) %>%
  mutate(
    xmax = pmax(CR1_bp, CR2_bp),
    tag = sprintf("%.1f%% | %s", Core_pid_pct, struct_note)
  )

rnaseq_rows <- cr_aligned %>% filter(is.na(CR1_bp))

p1b <- ggplot() +
  geom_hline(yintercept = seq(1.5, 14.5, by = 1), colour = "grey93", linewidth = 0.3) +
  geom_segment(data = cr_bars, aes(x = 0, xend = Length, y = y_off, yend = y_off, colour = Region),
               linewidth = 3.1, lineend = "butt") +
  scale_colour_manual(values = c("CR1 (3' of CYTB/trnT)" = "#D95F02", "CR2 (between trnP & trnL)" = "#2C7FB8"), name = NULL) +
  geom_text(data = cr_ann, aes(x = xmax + 55, y = y, label = tag),
            hjust = 0, size = 2.45, colour = "grey15") +
  geom_text(data = rnaseq_rows, aes(x = 50, y = y, label = "RNA-seq assembly (excluded from CR length comparison)"),
            hjust = 0, size = 2.35, fontface = "italic", colour = "grey55") +
  scale_x_continuous(limits = c(0, 3450), breaks = c(0, 500, 1000, 1500, 2000),
                     labels = comma, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 15.7), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 15.7), clip = "off") +
  labs(
    title = "B. Control region lengths (WGS), core CR1-CR2 identity & tRNA rearrangements",
    x = "Control region length (bp)"
  ) +
  theme_pub(9.5) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    plot.margin = margin(8, 12, 8, 2)
  )

# Igualar las alturas internas de los grobs para garantizar alineación exacta de las 15 filas
draw_fig1 <- function() {
  g1 <- ggplotGrob(p1a)
  g2 <- ggplotGrob(p1b)
  max_h <- unit.pmax(g1$heights, g2$heights)
  g1$heights <- max_h
  g2$heights <- max_h
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.18, 1.0), "null"))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1)); grid.draw(g1); popViewport()
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2)); grid.draw(g2); popViewport()
}
save_pub(draw_fig1, "Fig1_Phylogeny_and_CR_Architecture", w = 13.2, h = 7.0)

# =============================================================================
# FIGURA 2: DIVERSIDAD NUCLEOTÍDICA (pi) EN VENTANA DESLIZANTE Y POR GEN
# =============================================================================
win_df <- read.delim(file.path(met_dir, "03_sliding_window_pi_w200_s25.tsv"), stringsAsFactors = FALSE)
bnd_df <- read.delim(file.path(met_dir, "03_supermatrix_gene_boundaries.tsv"), stringsAsFactors = FALSE)
gen_df <- read.delim(file.path(met_dir, "02_per_gene_pi_and_dNdS.tsv"), stringsAsFactors = FALSE)

# Escalonar levemente ND4L y ATP8 para evitar roce con genes vecinos cortos
bnd_df <- bnd_df %>%
  mutate(
    shade = rep(c("a", "b"), length.out = n()),
    lbl_y = ifelse(Gene %in% c("ND4L", "ATP8"), 0.214, 0.231)
  )

win_long <- win_df %>%
  pivot_longer(cols = c(pi_Bothrops6sp, pi_Batrox6), names_to = "Dataset", values_to = "Pi") %>%
  mutate(Dataset = factor(Dataset,
    levels = c("pi_Bothrops6sp", "pi_Batrox6"),
    labels = c("Bothrops interspecific (6 species, WGS)", "B. atrox intraspecific (n = 6)")
  ))

p2a <- ggplot() +
  geom_rect(data = bnd_df, aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf, fill = shade),
            alpha = 0.45, show.legend = FALSE) +
  scale_fill_manual(values = c("a" = "grey93", "b" = "white")) +
  geom_vline(data = bnd_df, aes(xintercept = Start), colour = "grey82", linewidth = 0.25) +
  geom_line(data = win_long, aes(x = Midpoint, y = Pi, colour = Dataset), linewidth = 0.65) +
  scale_colour_manual(values = c("Bothrops interspecific (6 species, WGS)" = "#C85A17",
                                 "B. atrox intraspecific (n = 6)" = "#1B6B93"), name = NULL) +
  geom_text(data = bnd_df, aes(x = Midpoint, y = lbl_y, label = Gene),
            size = 2.35, fontface = "bold", colour = "grey25") +
  scale_x_continuous(labels = comma, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 0.245), breaks = seq(0, 0.20, by = 0.05)) +
  labs(
    title = "A. Sliding-window nucleotide diversity across 13 PCGs + 2 rRNAs (window = 200 bp, step = 25 bp)",
    x = "Alignment position (bp)",
    y = expression(bold("Nucleotide diversity (" * pi * ")"))
  ) +
  theme_pub(9.5) +
  theme(legend.position = c(0.84, 0.78), legend.background = element_rect(fill = "white", colour = "grey80", linewidth = 0.3))

gen_ord <- gen_df %>% arrange(desc(pi_Bothrops6sp)) %>% pull(Gene)
gen_long <- gen_df %>%
  select(Gene, Type, pi_Bothrops6sp, pi_Batrox6, SegSites_Batrox6, PIS_Bothrops6sp) %>%
  pivot_longer(cols = c(pi_Bothrops6sp, pi_Batrox6), names_to = "Dataset", values_to = "Pi") %>%
  mutate(
    Gene = factor(Gene, levels = gen_ord),
    Dataset = factor(Dataset,
      levels = c("pi_Bothrops6sp", "pi_Batrox6"),
      labels = c("Bothrops interspecific (6 spp.)", "B. atrox intraspecific (n = 6)")
    ),
    lbl = ifelse(Dataset == "B. atrox intraspecific (n = 6)", paste0("S=", SegSites_Batrox6), paste0("PIS=", PIS_Bothrops6sp))
  )

p2b <- ggplot(gen_long, aes(x = Gene, y = Pi, fill = Dataset)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_text(aes(label = lbl), position = position_dodge(width = 0.78),
            vjust = -0.35, size = 2.05, colour = "grey20") +
  scale_fill_manual(values = c("Bothrops interspecific (6 spp.)" = "#C85A17",
                               "B. atrox intraspecific (n = 6)" = "#1B6B93"), name = NULL) +
  scale_y_continuous(limits = c(0, 0.195), expand = c(0, 0)) +
  labs(
    title = "B. Per-gene nucleotide diversity with parsimony-informative (PIS) and segregating (S) site counts",
    x = "Mitochondrial locus (ranked by interspecific diversity)",
    y = expression(bold("Mean " * pi))
  ) +
  theme_pub(9.5) +
  theme(legend.position = c(0.85, 0.84), legend.background = element_rect(fill = "white", colour = "grey80", linewidth = 0.3))

draw_fig2 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(1.05, 1.0), "null"))))
  print(p2a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p2b, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
}
save_pub(draw_fig2, "Fig2_Nucleotide_Diversity_Pi", w = 11.5, h = 7.2)

# =============================================================================
# FIGURA 3: SELECCIÓN ML (PAML M0), SESGO DE HEBRA (SKEW) Y USO DE CODONES (RSCU)
# =============================================================================
sel_df  <- read.delim(file.path(met_dir, "06_codeml_M0_M7M8_Bothrops6sp.tsv"), stringsAsFactors = FALSE)
skew_df <- read.delim(file.path(met_dir, "05_strand_skew_Bothrops6sp.tsv"), stringsAsFactors = FALSE)
rscu_df <- read.delim(file.path(met_dir, "04_RSCU_Bothrops6sp.tsv"), stringsAsFactors = FALSE)

complex_map <- c(
  ND1="Complex I (NADH)", ND2="Complex I (NADH)", ND3="Complex I (NADH)",
  ND4L="Complex I (NADH)", ND4="Complex I (NADH)", ND5="Complex I (NADH)", ND6="Complex I (NADH)",
  CYTB="Complex III (Cyt b)",
  COX1="Complex IV (COX)", COX2="Complex IV (COX)", COX3="Complex IV (COX)",
  ATP6="Complex V (ATPase)", ATP8="Complex V (ATPase)"
)

sel_df <- sel_df %>%
  mutate(
    Complex = factor(complex_map[Gene], levels = c("Complex IV (COX)", "Complex III (Cyt b)", "Complex I (NADH)", "Complex V (ATPase)")),
    Gene = factor(Gene, levels = Gene[order(w_M0)])
  )

comp_cols <- c(
  "Complex IV (COX)"    = "#1B6B93",
  "Complex III (Cyt b)" = "#2E8B57",
  "Complex I (NADH)"    = "#D95F02",
  "Complex V (ATPase)"  = "#8E24AA"
)

p3a <- ggplot(sel_df, aes(x = Gene)) +
  geom_col(aes(y = w_M0, fill = Complex), width = 0.68, alpha = 0.9) +
  geom_point(aes(y = w_NG86, shape = "Pairwise NG86 (JC69)"), size = 2.2, colour = "grey15", fill = "white", stroke = 0.7) +
  geom_text(aes(y = pmax(w_M0, w_NG86) + 0.020, label = sprintf("%.3f", w_M0)), size = 2.35, colour = "grey15") +
  scale_fill_manual(values = comp_cols, name = "OXPHOS complex") +
  scale_shape_manual(values = c("Pairwise NG86 (JC69)" = 21), name = NULL) +
  scale_y_continuous(limits = c(0, 0.44), expand = c(0, 0)) +
  annotate("text", x = 3.8, y = 0.40,
           label = expression(italic("All 13 PCGs under strong purifying selection (" * omega * " << 1)")),
           size = 2.6, hjust = 0, colour = "grey25") +
  annotate("text", x = 3.8, y = 0.365,
           label = "Bars = PAML M0 (ML, F3x4); circles = pairwise NG86",
           size = 2.5, hjust = 0, colour = "grey30", fontface = "italic") +
  labs(
    title = "A. Purifying selection across 13 PCGs in Bothrops (6 spp.)",
    x = NULL,
    y = expression(bold("Non-synonymous / synonymous ratio (" * omega * " = dN/dS)"))
  ) +
  theme_pub(9.0) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    legend.position = c(0.24, 0.57),
    legend.text = element_text(size = 7.5),
    legend.title = element_text(size = 7.8, face = "bold")
  )

skew_df <- skew_df %>%
  mutate(PartLbl = ifelse(Partition == "12_PCGs_Hstrand", "12 PCGs (H-strand)", "ND6 (L-strand)"))

# Etiqueta azul elevada a y = -0.18 para quedar completamente libre de los puntos (y ~ -0.44)
p3b <- ggplot(skew_df, aes(x = AT_skew, y = GC_skew, colour = PartLbl, shape = PartLbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_point(size = 3.0, alpha = 0.9) +
  annotate("text", x = 0.08, y = -0.18, label = "12 PCGs (H-strand)\nAT-skew: +0.11 to +0.13\nGC-skew: -0.42 to -0.46",
           size = 2.55, colour = "#1B6B93", fontface = "bold") +
  annotate("text", x = -0.42, y = 0.38, label = "ND6 (L-strand)\nAT-skew: -0.51 to -0.54\nGC-skew: +0.59 to +0.67",
           size = 2.55, colour = "#C85A17", fontface = "bold") +
  scale_colour_manual(values = c("12 PCGs (H-strand)" = "#1B6B93", "ND6 (L-strand)" = "#C85A17"), name = NULL) +
  scale_shape_manual(values = c("12 PCGs (H-strand)" = 16, "ND6 (L-strand)" = 17), name = NULL) +
  coord_cartesian(xlim = c(-0.65, 0.30), ylim = c(-0.60, 0.78)) +
  labs(
    title = "B. Strand-specific compositional skew (6 Bothrops spp.)",
    x = "AT-skew = (A - T) / (A + T)",
    y = "GC-skew = (G - C) / (G + C)"
  ) +
  theme_pub(9.0) +
  theme(legend.position = "none")

# Panel 3C: corrección exacta con position_stack(vjust = 0.5) sobre TODAS las filas sin filtrar
aa3 <- c(A="Ala", C="Cys", D="Asp", E="Glu", F="Phe", G="Gly", H="His", I="Ile", K="Lys",
         L="Leu", M="Met", N="Asn", P="Pro", Q="Gln", R="Arg", S="Ser", T="Thr", V="Val", W="Trp", Y="Tyr")

rscu_ba <- rscu_df %>%
  filter(Species == "B_atrox_SRR31297167") %>%
  mutate(AA3 = aa3[AA]) %>%
  group_by(AA3) %>%
  arrange(AA3, Codon) %>%
  mutate(
    slot = factor(row_number()),
    codon_lbl = ifelse(RSCU >= 0.36, Codon, "")
  ) %>%
  ungroup()

# Paleta legible con alto contraste para texto oscuro en todos los bloques
slot_cols <- c("1" = "#74ADD1", "2" = "#ABD9E9", "3" = "#FDAE61", "4" = "#FEE090", "5" = "#66C2A5", "6" = "#CCECE6")

p3c <- ggplot(rscu_ba, aes(x = AA3, y = RSCU, fill = slot, group = slot)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
  geom_text(
    aes(label = codon_lbl),
    position = position_stack(vjust = 0.5),
    size = 2.05, colour = "grey10", fontface = "bold"
  ) +
  scale_fill_manual(values = slot_cols, guide = "none") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 6.4), breaks = 0:6) +
  labs(
    title = "C. Relative Synonymous Codon Usage (RSCU) across 13 PCGs of Bothrops atrox reference (SRR31297167)",
    x = "Amino acid (vertebrate mitochondrial code, transl_table = 2)",
    y = "Cumulative RSCU"
  ) +
  theme_pub(9.0)

draw_fig3 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, heights = unit(c(1.05, 1.0), "null"), widths = unit(c(1.25, 0.95), "null"))))
  print(p3a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p3b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p3c, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
}
save_pub(draw_fig3, "Fig3_Selection_Skew_and_RSCU", w = 12.0, h = 7.8)
