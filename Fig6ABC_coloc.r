# ==============================================================================
# HAS2 (Fibroblasts) vs FEV1/FVC Colocalization Plotting (Data-driven version)
# Unified legend / Final publication version
# ==============================================================================
# [0] Load required packages
library(ggplot2)
library(dplyr)
library(patchwork)
library(viridis)
library(ggrepel)
library(tidyr)

# ------------------------------------------------------------------------------
# [1] Data merging and preprocessing (Data-driven, no hardcoding)
# ------------------------------------------------------------------------------
cat("[STEP 1] Constructing plot data...\n")

# Merge coloc.abf results ($results) with original data containing P-values (merged_dat)
plot_dat <- merged_dat %>%
  dplyr::select(
    pos_key = pos_key_hg19, 
    p_exp = P_value_exp, 
    p_out = P_value_out
  ) %>%
  # Split coordinate info (e.g., "8:121000500") into chromosome and position (bp)
  tidyr::separate(pos_key, into = c("chr", "pos"), sep = ":", remove = FALSE, convert = TRUE) %>%
  # Convert position to Megabases (Mb)
  dplyr::mutate(pos_mb = pos / 1e6) %>%
  # Join Coloc results (H4 probability per SNP = PIP)
  dplyr::inner_join(
    coloc_results$results %>% dplyr::select(snp, SNP.PP.H4), 
    by = c("pos_key" = "snp")
  )

# Data-driven extraction of the top SNP
top_snp <- plot_dat %>%
  dplyr::arrange(desc(SNP.PP.H4)) %>%
  dplyr::slice(1)

lead_pos <- top_snp$pos_mb
lead_label <- top_snp$pos_key

cat(sprintf(" -> 🎯 Automatically extracted Top SNP: %s (PIP = %.3f)\n", lead_label, top_snp$SNP.PP.H4))

# ------------------------------------------------------------------------------
# [2] Define plot function (LocusZoom Style)
# ------------------------------------------------------------------------------
plot_locuszoom <- function(dat, y_var, top_dat, lead_pos_mb, y_label, title) {
  ggplot(dat, aes(x = pos_mb, y = -log10(.data[[y_var]]))) +
    # Background SNPs (colored by PIP)
    geom_point(aes(fill = SNP.PP.H4), shape = 21, color = "black", alpha = 0.7, size = 2, stroke = 0.2) +
    # Vertical dashed line passing through the top SNP
    geom_vline(xintercept = lead_pos_mb, linetype = "dashed", color = "grey30", alpha = 0.6) +
    # Highlight the top SNP
    geom_point(data = top_dat, aes(x = pos_mb, y = -log10(.data[[y_var]])), 
               shape = 23, fill = "#9932CC", color = "black", size = 4.5, stroke = 1.1) +
    # Label the top SNP
    geom_text_repel(data = top_dat, aes(x = pos_mb, y = -log10(.data[[y_var]]), label = pos_key),
                    box.padding = 1, point.padding = 0.3, fontface = "bold", size = 4, color = "black") +
    # Unify legend title to "Coloc PIP"
    scale_fill_viridis_c(option = "plasma", name = "Coloc PIP") +
    theme_bw() + 
    theme(
      panel.grid.minor = element_blank(),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 12)
    ) +
    labs(title = title, x = "Chromosome 8 Position (Mb, hg19)", y = y_label)
}

# ------------------------------------------------------------------------------
# [3] Generate Panels
# ------------------------------------------------------------------------------
cat("[STEP 2] Generating individual panels...\n")

# Panel A: eQTL (Fibroblasts) LocusZoom
pA <- plot_locuszoom(plot_dat, "p_exp", top_snp, lead_pos, 
                     expression(-log[10](italic(P))), 
                     "A. HAS2 Expression in Fibroblasts (cis-eQTL)") +
      theme(axis.title.x = element_blank(), axis.text.x = element_blank()) # Share X-axis

# Panel B: GWAS (FEV1/FVC) LocusZoom
pB <- plot_locuszoom(plot_dat, "p_out", top_snp, lead_pos, 
                     expression(-log[10](italic(P))), 
                     "B. FEV1/FVC GWAS (GCST007431)")

# Panel C: Colocalization P-value Scatter
pC <- ggplot(plot_dat, aes(x = -log10(p_exp), y = -log10(p_out))) +
  geom_point(aes(fill = SNP.PP.H4), shape = 21, color = "black", size = 2.5, alpha = 0.8, stroke = 0.2) +
  geom_point(data = top_snp, aes(x = -log10(p_exp), y = -log10(p_out)), 
             shape = 23, fill = "#9932CC", color = "black", size = 4.5, stroke = 1.1) +
  geom_text_repel(data = top_snp, aes(label = pos_key), fontface = "bold", size = 4.5) +
  # Unify legend title to "Coloc PIP"
  scale_fill_viridis_c(option = "plasma", name = "Coloc PIP") +
  theme_bw() + 
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold")
  ) +
  labs(
    title = "C. Colocalization PIP Scatter", 
    x = bquote(italic(HAS2)~eQTL~(-log[10](italic(P)))), 
    y = bquote(FEV1/FVC~GWAS~(-log[10](italic(P))))
  )

# ------------------------------------------------------------------------------
# [4] Combine and Export Plots
# ------------------------------------------------------------------------------
cat("[STEP 3] Combining plots and exporting to file...\n")

# Use patchwork to arrange A and B vertically, and C on the right
final_plot <- (pA / pB) | pC
final_plot <- final_plot + plot_layout(widths = c(1.5, 1), guides = "collect")

# Add main title and Coloc summary
overall_pp_h4 <- coloc_results$summary["PP.H4.abf"]
final_plot <- final_plot + plot_annotation(
  title = "Genetic Colocalization: Fibroblasts HAS2 eQTL and FEV1/FVC GWAS",
  subtitle = sprintf("Strong evidence of shared causal variant (Coloc PP.H4 = %.1f%%)", overall_pp_h4 * 100),
  theme = theme(plot.title = element_text(size = 16, face = "bold"))
)

# Save (High-resolution PDF and PNG)
dir_path <- "./data/"
if (!dir.exists(dir_path)) {
  dir.create(dir_path, recursive = TRUE)
}

ggsave(paste0(dir_path, "Figure_Coloc_HAS2_Fibroblasts_Final.pdf"), plot = final_plot, width = 14, height = 7)
ggsave(paste0(dir_path, "Figure_Coloc_HAS2_Fibroblasts_Final.png"), plot = final_plot, width = 14, height = 7, dpi = 300)

cat("✅ Success! 'Figure_Coloc_HAS2_Fibroblasts_Final.pdf' has been generated in the data directory.\n")