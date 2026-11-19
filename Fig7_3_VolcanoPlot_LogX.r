
# ==============================================================================
# HAS2 PheWAS Volcano Plot Generation (Publication Ready - Log X-axis)
# Description: Generates Figure 7 with directionally aligned betas,
#              strict Bonferroni significance thresholds, and a pseudo-log10 
#              transformed X-axis (symlog) to handle extreme outliers elegantly.
# Dependencies: ggplot2, ggrepel, dplyr, readr, scales
# ==============================================================================
library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)
library(scales) # Required for the pseudo-log transformation

# 1. Path Setup (Universal Relative Path)
dir_path <- "."
setwd(dir_path)

# 2. Data Loading & Harmonization
data_file <- "rs34048318_rs10505411_GWAS_Checkpoint.csv"
if (!file.exists(data_file)) {
  stop(paste("Data file not found:", data_file))
}
all_data <- read_csv(data_file, show_col_types = FALSE)

# 3. Force Directional Alignment & Calculate Plotting Metrics
plot_data <- all_data %>%
  mutate(
    beta = as.numeric(beta),
    p = as.numeric(p),
    target_ea = case_when(
      rsid == "rs34048318" ~ "A",
      rsid == "rs10505411" ~ "G",
      TRUE ~ ea
    ),
    aligned_beta = ifelse(toupper(ea) == target_ea, beta, -beta)
  ) %>%
  group_by(rsid) %>%
  mutate(
    bonf_threshold_p = 0.05 / n(), 
    p_bonferroni = p.adjust(p, method = "bonferroni"),
    is_bonf_sig = p_bonferroni < 0.05
  ) %>%
  ungroup() %>%
  mutate(
    log10_p = -log10(p),
    point_color = case_when(
      is_bonf_sig & aligned_beta > 0 ~ "Significant (Positive)",
      is_bonf_sig & aligned_beta < 0 ~ "Significant (Negative)",
      TRUE ~ "Non-significant"
    ),
    label_trait = ifelse(is_bonf_sig | p < 5e-4, trait, "")
  )

# ==============================================================================
# 4. Plotting Function Definition (with symlog X-axis)
# ==============================================================================
create_volcano <- function(data_subset, snp, target_allele, cell_type, bonf_p) {
  
  title_text <- sprintf("PheWAS for %s (%s HAS2 eQTL)", snp, cell_type)
  xlab_text <- sprintf("Effect size of HAS2-downregulating allele (GWAS Beta, %s-%s)", snp, target_allele)
  
  p <- ggplot(data_subset, aes(x = aligned_beta, y = log10_p)) +
    geom_point(aes(color = point_color), alpha = 0.7, size = 2.5) +
    scale_color_manual(values = c("Non-significant" = "grey75", 
                                  "Significant (Positive)" = "firebrick", 
                                  "Significant (Negative)" = "steelblue")) +
    
    # CRITICAL FIX: Pseudo-log10 (symlog) transformation for the X-axis
    # This prevents extreme outliers from compressing the central data cluster
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.05, base = 10),
                       breaks = c(-10, -1, -0.1, -0.01, 0, 0.01, 0.1, 1, 10)) +
                       
    # Strict Bonferroni significance line (Red dashed)
    geom_hline(yintercept = -log10(bonf_p), linetype = "dashed", color = "red", linewidth = 0.8) +
    # Zero effect line (Grey dashed)
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    
    # Repel labels
    geom_text_repel(aes(label = label_trait), size = 3.5, max.overlaps = 20, 
                    box.padding = 0.5, point.padding = 0.3, segment.color = 'grey50') +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 14),
      axis.title.x = element_text(size = 11, margin = margin(t = 10)),
      axis.title.y = element_text(size = 12, margin = margin(r = 10)),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "grey90", linetype = "dotted")
    ) +
    labs(title = title_text, x = xlab_text, y = expression("-log"[10]*"(P-value)"))
  
  return(p)
}

# ==============================================================================
# 5. Generate and Save Plots
# ==============================================================================
# Panel A (rs34048318)
data_rs34 <- plot_data %>% filter(rsid == "rs34048318")
bonf_rs34 <- unique(data_rs34$bonf_threshold_p)
p_rs34 <- create_volcano(data_rs34, "rs34048318", "A", "Fibroblast", bonf_rs34)
ggsave("Figure_7A_rs34048318_Volcano_LogX.pdf", p_rs34, width = 9, height = 7)
ggsave("Figure_7A_rs34048318_Volcano_LogX.png", p_rs34, width = 9, height = 7, dpi = 300)

# Panel B (rs10505411)
data_rs10 <- plot_data %>% filter(rsid == "rs10505411")
bonf_rs10 <- unique(data_rs10$bonf_threshold_p)
p_rs10 <- create_volcano(data_rs10, "rs10505411", "G", "Muscle/Smooth Muscle", bonf_rs10)
ggsave("Figure_7B_rs10505411_Volcano_LogX.pdf", p_rs10, width = 9, height = 7)
ggsave("Figure_7B_rs10505411_Volcano_LogX.png", p_rs10, width = 9, height = 7, dpi = 300)

message(">> Success! Volcano plots with pseudo-log10 X-axis generated.")
