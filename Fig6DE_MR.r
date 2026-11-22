# Legacy script. For the revised Figure 6D–E, follow figure6de/README.md.
# https://github.com/t-kiwamoto-univ/HAS2_analysis_2026/blob/main/figure6de/README.md

message("Legacy script. For the revised Figure 6D–E, follow figure6de/README.md")

# ==============================================================================
# HAS2 MR Forest Plots (Corrected Statistical Scaling - D1, D2, E Version)
# Objective: strictly separate continuous traits (Beta) from binary traits (OR)
# ==============================================================================
library(dplyr)
library(ggplot2)
library(readr)
library(stringr)
library(forcats)

# 1. Data Loading and Path Setup
# ------------------------------------------------------------------------------
dir_path  <- "./data/"
data_file <- paste0(dir_path, "HAS2_All_Outcomes_with_F_stat.csv")

mr_data <- read_tsv(data_file, show_col_types = FALSE)
if(!"outcome" %in% names(mr_data)) {
  mr_data <- read_csv(data_file, show_col_types = FALSE)
}

mr_data <- mr_data %>%
  filter(!is.na(outcome) & outcome != "") %>% 
  mutate(
    Outcome_clean = str_trim(str_remove(outcome, "\\|\\|.*")),
    pval_format = formatC(pval, format = "e", digits = 2),
    Label = sprintf("%s (P=%s)", Outcome_clean, pval_format),
    Significant = ifelse(pval < 0.05, "P < 0.05", "Not Sig"),
    # Calculate exact 95% CI for Beta (Continuous traits)
    beta_lci95 = b - 1.96 * se,
    beta_uci95 = b + 1.96 * se
  )

# 2. Define Plot Generation Functions (Separated by Trait Type)
# ------------------------------------------------------------------------------

# Function for Continuous Traits (Effect Size Beta, Null = 0, Linear Scale)
plot_forest_beta <- function(df, title_text) {
  df <- df %>% arrange(desc(Outcome_clean)) %>% mutate(Label = fct_inorder(Label))
  
  p <- ggplot(df, aes(x = b, y = Label, xmin = beta_lci95, xmax = beta_uci95, color = Significant)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.8) +
    geom_pointrange(size = 0.8, fatten = 3.5) +
    scale_color_manual(values = c("P < 0.05" = "#B22222", "Not Sig" = "#4F4F4F")) +
    theme_bw() +
    theme(
      axis.text.y = element_text(size = 11, color = "black"),
      axis.text.x = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 14, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    ) +
    labs(title = title_text, x = "MR Effect Size (Beta) (95% CI)", y = NULL)
  return(p)
}

# Function for Binary Traits (Odds Ratio, Null = 1, Log10 Scale)
plot_forest_or <- function(df, title_text, custom_order = NULL) {
  if (!is.null(custom_order)) {
    df <- df %>% mutate(Outcome_clean = factor(Outcome_clean, levels = custom_order)) %>%
      arrange(desc(Outcome_clean)) %>% mutate(Label = fct_inorder(Label))
  } else {
    df <- df %>% arrange(desc(or)) %>% mutate(Label = fct_inorder(Label))
  }
  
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
    labs(title = title_text, x = "Mendelian Randomization Odds Ratio (95% CI)", y = NULL)
  return(p)
}

# 3. Define Target Traits
# ------------------------------------------------------------------------------
resp_continuous <- c("Lung function (FEV1/FVC)", "Forced expiratory volume in 1-second (FEV1)", "Lung function (FVC)")
resp_binary_order <- c("Asthma (only as main-diagnosis)", "COPD", "Bronchiectasis", "Idiopathic pulmonary fibrosis")
cv_traits <- c("Coronary artery disease (SPA correction)", "Heart failure", "Stroke", "Ischemic stroke", 
               "Ischemic stroke (large artery atherosclerosis)", "Ischemic stroke (cardioembolic)", "Ischemic stroke (small-vessel)")

# 4. Extract Data and Generate Plots
# ------------------------------------------------------------------------------
# Panel D1: Respiratory Function (Continuous)
df_resp_cont <- mr_data %>% filter(exposure == "Cells - Cultured fibroblasts" & Outcome_clean %in% resp_continuous)
p_resp_cont <- plot_forest_beta(df_resp_cont, "D1. Fibroblast HAS2 eQTL on Lung Function (Continuous)")

# Panel D2: Respiratory Diseases (Binary)
df_resp_bin <- mr_data %>% filter(exposure == "Cells - Cultured fibroblasts" & Outcome_clean %in% resp_binary_order)
p_resp_bin <- plot_forest_or(df_resp_bin, "D2. Fibroblast HAS2 eQTL on Respiratory Diseases (Binary)", custom_order = resp_binary_order)

# Panel E: Cardiovascular/Systemic (Binary)
df_cv <- mr_data %>% filter(exposure == "Muscle - Skeletal" & Outcome_clean %in% cv_traits)
p_cv <- plot_forest_or(df_cv, "E. Muscle HAS2 eQTL on Cardiovascular Phenotypes")

# 5. Export Graphics
# ------------------------------------------------------------------------------
ggsave(paste0(dir_path, "Figure_6_PanelD1_LungFunction_Beta.pdf"), plot = p_resp_cont, width = 9, height = 3.5)
ggsave(paste0(dir_path, "Figure_6_PanelD2_RespDiseases_OR.pdf"), plot = p_resp_bin, width = 9, height = 3.5)
ggsave(paste0(dir_path, "Figure_6_PanelE_Cardiovascular_OR.pdf"), plot = p_cv, width = 9, height = 4)

cat("✅ Success! Statistically corrected Forest plots generated (Panels D1, D2, E).\n")
