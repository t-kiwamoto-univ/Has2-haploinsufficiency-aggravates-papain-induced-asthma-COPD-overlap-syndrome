# ==========================================
# High-Throughput Cell Type Composition Analysis for Frontiers in Immunology
# Objective: Generate publication-ready stacked bar plots for ALL 6 samples (n=2 per group: WC, WP, HP)
# Strategy: Avoid pseudoreplication, demonstrate within-group replicate consistency, ensure 100% transparency.
# ==========================================
import os
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm

# ==========================================
# 1. Directory setup and data loading
# ==========================================
root_dir = "./data/"
out_dir = os.path.join(root_dir, "Supplemental_Figures")
os.makedirs(out_dir, exist_ok=True)

data_path = os.path.join(root_dir, "038-1_annotated_final.h5ad") 
if 'adata' not in locals():
    print(f"Loading AnnData from: {data_path}")
    adata = sc.read_h5ad(data_path)

# ==========================================
# 2. Detect and format metadata columns
# ==========================================
SAMPLE_COL = 'sample'

# Prioritize 'cell_type_individual' if it exists in metadata
possible_celltype_cols = ['cell_type_individual', 'cell_type', 'annotated_cell_type', 'cell_type_annotation', 'annotation']
CELLTYPE_COL = None

for col in possible_celltype_cols:
    if col in adata.obs.columns:
        CELLTYPE_COL = col
        break

if CELLTYPE_COL is None:
    # Fallback if no matching column is found
    raise KeyError(f"Cell type column not found in adata.obs. Available columns: {list(adata.obs.columns)}")

print(f"Using Sample Column: '{SAMPLE_COL}' | Cell Type Column: '{CELLTYPE_COL}'")

# ==========================================
# 3. Define sample order and normalize sample names for all 6 samples
# ==========================================
# Standard order for the 6 samples (WC, WP, HP)
all_samples = list(adata.obs[SAMPLE_COL].unique())

def get_sort_key(smp_name):
    smp_str = str(smp_name).upper()
    if 'WC' in smp_str: group_order = 0
    elif 'WP' in smp_str: group_order = 1
    elif 'HP' in smp_str: group_order = 2
    else: group_order = 3
    return (group_order, smp_str)

ordered_samples = sorted(all_samples, key=get_sort_key)
print(f"Sample Ordering ({len(ordered_samples)} samples): {ordered_samples}")

# ==========================================
# 4. Calculate crosstab (Proportion %)
# ==========================================
# Calculate cell proportions (%) for each sample (n=1) to avoid pseudoreplication
ct_counts = pd.crosstab(adata.obs[SAMPLE_COL], adata.obs[CELLTYPE_COL])
ct_prop = ct_counts.div(ct_counts.sum(axis=1), axis=0) * 100

# Reorder samples based on defined order
ct_prop = ct_prop.reindex(ordered_samples)

# Sort cell types (columns) by mean abundance to improve plot and legend readability
mean_abundance = ct_prop.mean(axis=0).sort_values(ascending=False)
ct_prop = ct_prop[mean_abundance.index]

# Export raw data as CSV (Full data disclosure for reviewers)
csv_path = os.path.join(out_dir, "CellType_Proportions_All_6_Samples.csv")
ct_prop.to_csv(csv_path)
print(f"📄 Full proportion table saved to: {csv_path}")

# ==========================================
# 5. Generate Publication-Grade Color Palette
# ==========================================
num_celltypes = len(ct_prop.columns)

# Automatically select a distinct colormap even for many cell types
if num_celltypes <= 20:
    colors = plt.cm.tab20.colors
else:
    # Combine colormaps to prevent color overlap if > 20 cell types
    cmap1 = plt.cm.get_cmap('tab20', 20)(np.linspace(0, 1, 20))
    cmap2 = plt.cm.get_cmap('tab20b', 20)(np.linspace(0, 1, 20))
    cmap3 = plt.cm.get_cmap('tab20c', 20)(np.linspace(0, 1, 20))
    all_colors = np.vstack((cmap1, cmap2, cmap3))
    colors = all_colors[:num_celltypes]

# ==========================================
# 6. Draw reviewer-ready, high-resolution 100% stacked bar plot
# ==========================================
fig, ax = plt.subplots(figsize=(11, 7), dpi=300)

# Draw stacked bars
bottom = np.zeros(len(ct_prop))
bars = []

for idx, col_name in enumerate(ct_prop.columns):
    values = ct_prop[col_name].values
    bar = ax.bar(
        ct_prop.index, 
        values, 
        bottom=bottom, 
        label=col_name, 
        color=colors[idx % len(colors)],
        edgecolor='black', 
        linewidth=0.3,
        width=0.65
    )
    bottom += values

# Visually emphasize boundaries between groups (WC, WP, HP)
# Detect group transition positions based on sample names
group_boundaries = []
for i in range(len(ordered_samples) - 1):
    curr_smp = str(ordered_samples[i])
    next_smp = str(ordered_samples[i+1])
    curr_group = "WC" if "WC" in curr_smp else ("WP" if "WP" in curr_smp else "HP")
    next_group = "WC" if "WC" in next_smp else ("WP" if "WP" in next_smp else "HP")
    if curr_group != next_group:
        group_boundaries.append(i + 0.5)

for vline_pos in group_boundaries:
    ax.axvline(x=vline_pos, color='black', linestyle='--', linewidth=1.2, alpha=0.7)

# Decorate X and Y axes
ax.set_ylabel("Proportion of Cell Types (%)", fontsize=14, fontweight='bold')
ax.set_ylim(0, 100)
ax.set_xlim(-0.6, len(ordered_samples) - 0.4)

# Format X-axis labels for readability (Sample Name + Group)
clean_labels = []
for smp in ordered_samples:
    s_str = str(smp)
    if 'WC' in s_str: grp = "WC"
    elif 'WP' in s_str: grp = "WP"
    elif 'HP' in s_str: grp = "HP"
    else: grp = ""
    clean_labels.append(f"{s_str}\n({grp})")

# [Fix] Set rotation=45 and ha='right' to prevent text overlap
ax.set_xticks(range(len(ordered_samples)))
ax.set_xticklabels(clean_labels, rotation=45, ha='right', fontsize=11, fontweight='bold')

ax.set_title("Overall Spatial Cell Type Composition Across All Anatomical Replicates (n=6)", 
             fontsize=15, fontweight='bold', pad=15)

# Remove grid and unnecessary borders
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(axis='y', linestyle=':', alpha=0.5)

# Optimal legend placement (Pre-sorted by mean abundance)
ax.legend(
    bbox_to_anchor=(1.02, 1.0), 
    loc='upper left', 
    frameon=True, 
    facecolor='white',
    edgecolor='none',
    fontsize=8.5,
    title="Cell Types (Sorted by Mean %)",
    title_fontsize=10,
    ncol=2 if num_celltypes > 25 else 1
)

# Adjust layout to prevent X-axis labels from being cut off
plt.tight_layout()

# Save images (PNG & PDF)
png_out = os.path.join(out_dir, "FigS4_CellType_Composition_All6Samples.png")
pdf_out = os.path.join(out_dir, "FigS4_CellType_Composition_All6Samples.pdf")

plt.savefig(png_out, dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(pdf_out, format='pdf', bbox_inches='tight')

print(f"✅ Composition plots successfully saved:")
print(f"   - PNG: {png_out}")
print(f"   - PDF: {pdf_out}")

plt.show()