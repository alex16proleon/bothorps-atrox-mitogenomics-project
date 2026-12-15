#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

met_dir <- "results/comparative_15mito/metrics"
fig_dir <- "results/comparative_15mito/figures"

edges <- read.delim(file.path(met_dir, "07_tree_aa_edges.tsv"), stringsAsFactors = FALSE)
nodes <- read.delim(file.path(met_dir, "07_tree_aa_nodes.tsv"), stringsAsFactors = FALSE)

tip_meta <- data.frame(
  label = c(
    "B_atrox_SRR31297167", "B_atrox_Ba_PM", "B_atrox_Ba_24h", "B_atrox_SRR26825355",
    "B_atrox_SRR13153638", "B_atrox_SRR1953003", "Bothrops_jararaca", "Bothrops_insularis",
    "Bothrops_diporus", "Bothrops_pubescens", "Bothrops_pictus", "Lachesis_muta",
    "Crotalus_adamanteus", "Crotalus_horridus", "Boa_constrictor"
  ),
  display = c(
    "B. atrox (SRR31297167, WGS ref.)", "B. atrox (Ba_PM, Peru, RNA-seq)",
    "B. atrox (Ba_24h, Peru, RNA-seq)", "B. atrox (SRR26825355, Acre, RNA-seq)",
    "B. atrox (SRR13153638, RNA-seq)", "B. atrox (SRR1953003, Para, RNA-seq)",
    "Bothrops jararaca (NC_030760)", "Bothrops insularis (PX647012)",
    "Bothrops diporus (NC_039649)", "Bothrops pubescens (NC_039648)",
    "Bothrops pictus (CM177830)", "Lachesis muta (NC_081003)",
    "Crotalus adamanteus (NC_041524)", "Crotalus horridus (HM641837)",
    "Boa constrictor (NC_007398)"
  ),
  clade = c(
    rep("B. atrox (Amazonian)", 6), rep("jararaca clade", 2),
    rep("neuwiedi clade", 2), "B. pictus (basal)",
    rep("Crotalinae outgroups", 3), "Boidae outgroup"
  ),
  source = c("WGS", rep("RNA-seq", 5), rep("WGS", 9)),
  stringsAsFactors = FALSE
)

tips_df <- nodes %>% filter(is_tip == 1) %>% left_join(tip_meta, by = "label")
int_df  <- nodes %>% filter(is_tip == 0, label != "", label != "root") %>%
  mutate(ufboot = as.numeric(sub(".*/", "", label)), strong = ufboot >= 80)

clade_cols <- c(
  "B. atrox (Amazonian)" = "#1B6B93", "jararaca clade" = "#2E8B57",
  "neuwiedi clade" = "#C85A17", "B. pictus (basal)" = "#7E57C2",
  "Crotalinae outgroups" = "#546E7A", "Boidae outgroup" = "#78909C"
)

p_aa <- ggplot() +
  geom_segment(data = edges, aes(x = x, xend = xend, y = y, yend = yend, linetype = factor(truncated)),
               linewidth = 0.55, colour = "grey20", show.legend = FALSE) +
  scale_linetype_manual(values = c("0" = "solid", "1" = "dashed")) +
  annotate("text", x = 0.08, y = 1.0, label = "//", fontface = "bold", size = 3.5, colour = "grey20") +
  annotate("text", x = 0.08, y = 1.38, label = "0.46 subst/site", size = 2.4, colour = "grey35", fontface = "italic") +
  geom_point(data = tips_df, aes(x = x, y = y, colour = clade, shape = source), size = 2.4) +
  scale_colour_manual(values = clade_cols, name = "Lineage") +
  scale_shape_manual(values = c("WGS" = 16, "RNA-seq" = 1), name = "Assembly") +
  geom_text(data = tips_df, aes(
    x = x + 0.005, y = y, label = display,
    fontface = ifelse(label %in% c("B_atrox_SRR31297167", "B_atrox_Ba_24h", "B_atrox_Ba_PM"), "bold.italic", "italic")
  ), hjust = 0, size = 2.9, colour = "grey10") +
  geom_label(
    data = int_df, aes(x = x - 0.003, y = y + 0.28, label = label),
    hjust = 1, size = 2.25, fontface = "bold",
    colour = ifelse(int_df$strong, "grey15", "#B71C1C"),
    fill = alpha("white", 0.8), label.size = 0, label.padding = unit(0.06, "lines")
  ) +
  annotate("segment", x = 0.01, xend = 0.03, y = 0.35, yend = 0.35, linewidth = 0.65, colour = "grey15") +
  annotate("text", x = 0.02, y = 0.05, label = "0.02 subst/site", size = 2.6, colour = "grey15") +
  coord_cartesian(xlim = c(0, 0.32), ylim = c(0, 15.7), clip = "off") +
  labs(
    title = "Supplementary Figure S1. Partitioned ML amino-acid phylogeny (13 PCGs, 3,802 aa)",
    subtitle = "Node values: SH-aLRT (%) / UFBoot (%). Confirms full topological congruence with NT tree within Bothrops."
  ) +
  theme_void(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.5, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8.5, colour = "grey30", margin = margin(b = 8)),
    legend.position = "bottom", legend.box = "vertical",
    plot.margin = margin(10, 12, 10, 10)
  ) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 1))

stem <- file.path(fig_dir, "FigS1_Phylogeny_AA_Validation")
ggsave(paste0(stem, ".pdf"), p_aa, width = 8.8, height = 6.8, useDingbats = FALSE)
ggsave(paste0(stem, ".png"), p_aa, width = 8.8, height = 6.8, dpi = 300, bg = "white")
tryCatch({ svg(paste0(stem, ".svg"), width = 8.8, height = 6.8); print(p_aa); dev.off() }, error = function(e) NULL)
ggsave(paste0(stem, ".tif"), p_aa, width = 8.8, height = 6.8, dpi = 600, compression = "lzw", bg = "white")
cat("[OK] Exported:", paste0(stem, ".{pdf,png,svg,tif}\n"))
