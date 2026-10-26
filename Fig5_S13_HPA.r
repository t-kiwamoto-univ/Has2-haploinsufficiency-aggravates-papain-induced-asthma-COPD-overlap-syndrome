# ==============================================================================
# Script Name: HPA_Expression_Visualization.R
# Description: Generates DotPlots for (A) Relative Expression (Max-normalized) 
#              and (B) Absolute Expression (Log2) using Human Protein Atlas (HPA) data.
# Note: Raw data was manually retrieved from the HPA database.
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ------------------------------------------------------------------------------
# 1. Data Loading
# Raw single-cell transcriptomic data manually retrieved from HPA
# ------------------------------------------------------------------------------
data_text <- "Tissue	Cell_Name	HAS1	HAS2	HAS3	HYAL1	HYAL2	HYAL3	ACTA2	PDGFRA	Cell_number
Lung	Respiratory ciliated cells	0	0	3	0	0	0	0	0	553
Lung	Respiratory deuterosomal cells	0	0	3.1	3.1	35.2	2.1	0	0	31
Lung	Alveolar cells type 1	0	0	1.4	30.5	59.7	1.2	0	0	2608
Lung	Alveolar cells type 2	0	0	21	31.4	30.9	3.2	0	0	8222
Lung	Transitional alveolar cells	0	0	6.8	8.6	28.2	2.7	0	0	1176
Lung	Respiratory ionocytes	0	0	0	10.2	68.6	2.5	0	0	31
Lung	Respiratory basal cells	0	0	8.1	2.1	20	1.3	0	0	1332
Lung	Submucosal glandular cells	0	0	0	4.1	26.2	1.4	0	0	116
Lung	Respiratory secretory cells	0	0	2.8	5.2	35.1	3.2	0	0	607
Lung	Vascular endothelial cells	0.9	14	0.9	87.4	1113.9	1.8	0	0	11099
Lung	Lymphatic endothelial cells	0	0	1.4	35.6	626.6	3.6	0	0	230
Lung	Pericytes	0.8	12.2	1.4	3.8	36	1	808.2	4.7	555
Lung	Vascular smooth muscle cells	3.9	1.9	1.3	3.2	19.5	0.6	6319	0	289
Lung	Fibroblasts	61.5	125.9	0.6	1.8	16.2	0.6	113.6	290.7	886
Lung	Mast cells	0	0	0.4	0	0	12	0	0	1237
Lung	Neutrophils	15.7	3.1	0	6.3	25.1	0	0	3.1	385
Lung	Monocytes	21.5	0	0.7	1.4	0	1.3	0	0	2886
Lung	Macrophages	1.6	0	0.3	0	21.3	1.7	0	0	13132
Lung	T-cells	0	0	0.4	0	0	0.8	0	0	4072
Lung	Innate lymphoid cells	0	0	0	0	0	0	0	0	42
Lung	B-cells	0	0	1	0	0	0	0	0	274
Lung	Plasma cells	0	0	0	3	0	0	0	0	48
Lung	PDCs	0	0	0	0	0	0	0	0	18
Lung	NK-cells	0	0	0.7	1.2	0	0.7	0	0	1252
Vasculature	Schwann cells	0	17.1	0	2.7	15.3	0.3	0	0	365
Vasculature	Vascular endothelial cells	0	40.4	1.7	30.5	367.4	1.8	0	0	2998
Vasculature	Lymphatic endothelial cells	0	0	7.4	33.1	585.6	1.8	0	0	84
Vasculature	Pericytes	2.7	41.7	0.5	1.5	11.8	0.5	4380.8	0	702
Vasculature	Vascular smooth muscle cells	1.4	6.4	0.2	1.3	8.8	1	8482.3	73.5	5109
Vasculature	Fibroblasts	85	232.5	0.5	2.1	14	0.5	132.4	282.6	5507
Vasculature	Mast cells	4.8	3.6	0	0	0	4.8	0	0	149
Vasculature	Neutrophils	8.2	5.5	0	6.8	0	0.7	97.8	3.4	864
Vasculature	Monocytes	4.5	0	0.2	1.2	0	0.5	0	0	378
Vasculature	Macrophages	2.4	0	0.6	1.5	14.8	0.7	0	0	3059
Vasculature	T-cells	0	0	0.6	2.2	0	1.3	0	0	691
Vasculature	NK-cells	0	0	0.4	0.8	0	0.8	0	0	449
Skeletal Muscle	Myonuclei	0	9.8	1.4	9.6	2	0.2	0	0	13160
Skeletal Muscle	Vascular endothelial cells	0	5.1	5	7.8	18.4	1	0	3	110
Skeletal Muscle	Pericytes	0	0	0	5.8	0	0	697.4	0	33
Skeletal Muscle	Vascular smooth muscle cells	0	0	0	5	0	0	1293.7	0	33
Skeletal Muscle	Adipocytes	0	2.3	2.3	18.5	0	0	0	0	40
Skeletal Muscle	Fibro-adipogenic progenitors	0.5	60.9	1.9	6.6	0.9	0	55.5	45.3	738
Skeletal Muscle	Macrophages	0	0	1.9	8.8	0.6	0.6	0	0.6	266
Skeletal Muscle	Myosatellite cells	0	3.7	4.2	5.8	2.1	0.5	39.9	4.2	379"

df <- read.table(text = data_text, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 2. Data Preprocessing and Transformation
# ------------------------------------------------------------------------------
df_long <- df %>%
  # Calculate cell fractions relative to the total number of cells per tissue
  group_by(Tissue) %>%
  mutate(Tissue_Total = sum(Cell_number),
         Cell_Fraction_Percent = (Cell_number / Tissue_Total) * 100) %>%
  ungroup() %>%
  # Convert data to long format for ggplot2
  pivot_longer(
    cols = c(HAS1, HAS2, HAS3, HYAL1, HYAL2, HYAL3, ACTA2, PDGFRA),
    names_to = "Gene",
    values_to = "nCPM"
  ) %>%
  # Transform A (Max-norm): Normalize expression per gene (0 to 1 scale)
  group_by(Gene) %>%
  mutate(MaxNorm_Exp = nCPM / max(nCPM, na.rm = TRUE)) %>%
  ungroup() %>%
  # Transform B (Log2): Calculate absolute expression intensities
  mutate(Log2_Exp = log2(nCPM + 1)) %>%
  # Reorder factors for optimal visual hierarchy
  mutate(
    Tissue = factor(Tissue, levels = c("Lung", "Vasculature", "Skeletal Muscle")),
    Cell_Name = factor(Cell_Name, levels = rev(unique(Cell_Name))),
    Gene = factor(Gene, levels = c("HAS1", "HAS2", "HAS3", "HYAL1", "HYAL2", "HYAL3", "ACTA2", "PDGFRA")),
    Gene_Group = ifelse(Gene %in% c("ACTA2", "PDGFRA"), "Marker Genes", "HA Enzymes"),
    Gene_Group = factor(Gene_Group, levels = c("HA Enzymes", "Marker Genes"))
  )

# ------------------------------------------------------------------------------
# 3. Global Plot Theme Configuration
# Note: Replaced deprecated 'size' arguments with 'linewidth' to avoid warnings
# ------------------------------------------------------------------------------
base_theme <- theme_minimal(base_size = 12, base_family = "Helvetica") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title = element_blank(),
    strip.text.y = element_text(angle = 270, face = "bold", size = 11, color = "black"),
    strip.text.x = element_text(face = "bold", size = 12, color = "black", margin = margin(t = 6, b = 6)),
    strip.background = element_rect(fill = "gray93", color = "white"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    panel.grid.major = element_line(color = "gray95", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.4, "lines"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    plot.title = element_text(face = "bold", size = 14, hjust = 0, margin = margin(b = 15)),
    plot.margin = margin(t = 15, r = 15, b = 15, l = 15)
  )

# ------------------------------------------------------------------------------
# 4. Generate Plot (A): Relative Expression (Max-normalized per gene)
# Highlights the primary cell types expressing each specific gene
# ------------------------------------------------------------------------------
p_A <- ggplot(df_long, aes(x = Gene, y = Cell_Name)) +
  geom_point(aes(size = Cell_Fraction_Percent, color = MaxNorm_Exp), alpha = 0.9) +
  scale_size_continuous(range = c(1, 7), name = "Cell Fraction\nin Tissue (%)", breaks = c(1, 5, 10, 25, 50)) +
  scale_color_gradient(low = "#EDEDED", high = "#D73027", name = "Relative Exp.\n(Max-norm)", limits = c(0, 1)) +
  facet_grid(Tissue ~ Gene_Group, scales = "free", space = "free") +
  base_theme +
  ggtitle("(A) Relative Expression (Max-normalized per gene)")

# ------------------------------------------------------------------------------
# 5. Generate Plot (B): Absolute Expression (Log2(nCPM+1))
# Demonstrates the overall strength of expression across the tissue landscape
# ------------------------------------------------------------------------------
p_B <- ggplot(df_long, aes(x = Gene, y = Cell_Name)) +
  geom_point(aes(size = Cell_Fraction_Percent, color = Log2_Exp), alpha = 0.9) +
  scale_size_continuous(range = c(1, 7), name = "Cell Fraction\nin Tissue (%)", breaks = c(1, 5, 10, 25, 50)) +
  scale_color_gradient(low = "#EDEDED", high = "#88419D", name = "Absolute Exp.\nLog2(nCPM+1)") +
  facet_grid(Tissue ~ Gene_Group, scales = "free", space = "free") +
  base_theme +
  ggtitle("(B) Absolute Expression (Log2(nCPM+1))")

# ------------------------------------------------------------------------------
# 6. Export High-Resolution Figures
# ------------------------------------------------------------------------------
ggsave("Figure5_Relative_MaxNorm.pdf", plot = p_A, width = 9.5, height = 11.0, device = cairo_pdf)
ggsave("FigureS13_Absolute_Log2.pdf",   plot = p_B, width = 9.5, height = 11.0, device = cairo_pdf)

print("Visualization complete. High-resolution PDF files have been generated.")
