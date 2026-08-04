# ==============================================================================
# HAS2 MR Forest Plots (Focused & Custom Ordered - FEV1/FVC Top Version)
# ==============================================================================
library(dplyr)
library(ggplot2)
library(readr)
library(stringr)
library(forcats)

# 1. Data Loading and Path Setup
# ------------------------------------------------------------------------------
# Universal relative path for cross-platform reproducibility
dir_path  <- "./data/"
# Ensure compatibility with the exact output name from the previous MR execution script
data_file <- paste0(dir_path, "HAS2_All_Outcomes_with_F_stat.csv")

# Robust reading: attempt TSV first, fallback to CSV if the 'outcome' column is missing
mr_data <- read_tsv(data_file, show_col_types = FALSE)
if(!"outcome" %in% names(mr_data)) {
  mr_data <- read_csv(data_file, show_col_types = FALSE)
}

# Data Preprocessing: Clean outcome names and format P-values for labeling
mr_data <- mr_data %>%
  filter(!is.na(outcome) & outcome != "") %>% 
  mutate(
    Outcome_clean = str_trim(str_remove(outcome, "\\|\\|.*")),
    pval_format = formatC(pval, format = "e", digits = 2),
    Label = sprintf("%s (P=%s)", Outcome_clean, pval_format),
    Significant = ifelse(pval < 0.05, "P < 0.05", "Not Sig")
  )

# 2. Define Forest Plot Generation Function
# ------------------------------------------------------------------------------
plot_forest <- function(df, title_text, custom_order = NULL) {
  
  if (!is.null(custom_order)) {
    # If custom order is provided, apply it (reverse to display top-to-bottom)
    df <- df %>%
      mutate(Outcome_clean = factor(Outcome_clean, levels = custom_order)) %>%
      arrange(desc(Outcome_clean)) %>%
      mutate(Label = fct_inorder(Label))
  } else {
    # If no order is provided (e.g., Panel B), sort dynamically by Odds Ratio magnitude
    df <- df %>% 
      arrange(desc(or)) %>% 
      mutate(Label = fct_inorder(Label))
  }
  
  # Generate plot with logarithmic scale to prevent visual bias of Odds Ratios
  p <- ggplot(df, aes(x = or, y = Label, xmin = or_lci95, xmax = or_uci95, color = Significant)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.8) +
    geom_pointrange(size = 0.8, fatten = 3.5) +
    scale_color_manual(values = c("P < 0.05" = "#B22222", "Not Sig" = "#4F4F4F")) +
    scale_x_log10() + 
    theme_bw() +
    theme(
      axis.text.y = element_text(size = 11, color = "black"),
      axis.text.x = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 14, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    ) +
    labs(
      title = title_text,
      x = "Mendelian Randomization Odds Ratio (95% CI)",
      y = NULL
    )
  return(p)
}

# 3. Define Target Traits and Ordering
# ------------------------------------------------------------------------------
# Panel A: Respiratory traits (Fibroblasts instrument) - FEV1/FVC prioritized at the top
respiratory_traits_order <- c(
  "Lung function (FEV1/FVC)",
  "Forced expiratory volume in 1-second (FEV1)",
  "Lung function (FVC)",
  "Asthma (only as main-diagnosis)",
  "COPD",
  "Bronchiectasis",
  "Idiopathic pulmonary fibrosis"
)

# Panel B: Cardiovascular/Systemic traits (Muscle instrument) - Ordered automatically by OR
cv_traits <- c(
  "Coronary artery disease (SPA correction)",
  "Heart failure",
  "Stroke",
  "Ischemic stroke",
  "Ischemic stroke (large artery atherosclerosis)",
  "Ischemic stroke (cardioembolic)",
  "Ischemic stroke (small-vessel)"
)

# 4. Extract Data and Generate Plots per Panel
# ------------------------------------------------------------------------------
# Panel A: Localized Respiratory Effects
df_resp <- mr_data %>% 
  filter(exposure == "Cells - Cultured fibroblasts" & Outcome_clean %in% respiratory_traits_order)
p_resp <- plot_forest(df_resp, "A. Fibroblast HAS2 eQTL on Respiratory Phenotypes", custom_order = respiratory_traits_order)

# Panel B: Systemic/Cardiovascular Ramifications
df_cv <- mr_data %>% 
  filter(exposure == "Muscle - Skeletal" & Outcome_clean %in% cv_traits)
p_cv <- plot_forest(df_cv, "B. Muscle HAS2 eQTL on Cardiovascular Phenotypes")

# 5. Export Publication-Ready Vector Graphics
# ------------------------------------------------------------------------------
ggsave(paste0(dir_path, "Figure_6_PanelD_Respiratory_Ordered.pdf"), plot = p_resp, width = 9, height = 4)
ggsave(paste0(dir_path, "Figure_6_PanelE_Cardiovascular.pdf"), plot = p_cv, width = 9, height = 4)

cat("✅ Success! Forest plots generated and exported to PDF format successfully.\n")