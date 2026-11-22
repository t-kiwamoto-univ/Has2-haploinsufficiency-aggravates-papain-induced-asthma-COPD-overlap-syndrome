# ==========================================
# Cell 4: Gene expression trend heatmap per cell type (Descriptive stats / Safety-first version)
# Comparisons: WP vs WC, HP vs WP
# Outputs: CSV, PDF, SVG, PNG (300dpi)
# ==========================================
import os
from spatial_inputs import cell_column, required_genes, require_sections, sample_column
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import anndata as ad

# ==========================================
# 0. Set paths and load data
# ==========================================
# General relative path for reproducibility
root_dir = "./"
file_name = "038-1_annotated_final.h5ad"
file_path = os.path.join(root_dir, "data", file_name)

if not os.path.exists(file_path):
    raise FileNotFoundError(f"File not found: {file_path}. Please ensure the data exists in the relative path.")

print(f"Loading annotated data from: {file_path}")
adata = ad.read_h5ad(file_path)

GROUP_COL = "Group"
comparisons = [("WC", "WP"), ("WP", "HP")]

# Set output directories
output_dir = os.path.join(root_dir, "plots", "heatmap")
os.makedirs(output_dir, exist_ok=True)

# ==========================================
# 1. Cell type hierarchy and target genes (Fixed typos)
# ==========================================
# Corrected "Aveolar" to "Alveolar" and ensured consistent naming.
# IMPORTANT: If your original anndata explicitly uses "Aveolar", you must 
# rename those categories within adata before running this loop, or map them here.
cell_hierarchy = {
    "01_Epithelial_AT1_AT2": [
        "AT1/AT2", "Alveolar type 1 cell", "Alveolar type 2 cell", 
        "pulmonary alveolar type 1 cell", "pulmonary alveolar type 2 cell", 
        "Sox9+/Id2+ Epithelial Cell", "pulmonary alveolar epithelial cell", "Basal cell"
    ],
    "02_Mesenchymal_Fibro": [
        "Airway smooth muscle cell", "Alveolar fibroblast 1", 
        "Secondary crest myofibroblast", "Vascular smooth muscle cell", 
        "adventitial fibroblast", "alveolar adventitial fibroblast", 
        "alveolar type 1 fibroblast cell", "fibroblast of lung", 
        "vascular associated smooth muscle cell", "Proliferative mesenchymal progenitor"
    ],
    "03_Granulocyte_Mast": [
        "Eosinophils", "Active eosinophils", "Basal eosinophils", 
        "Circulating eosinophils", "Mast cell", "Basophil cell"
    ],
    "04_B_Plasma": ["B cell", "plasma cell"],
    "05_T_cells": ["T cell", "CD4+ T cell", "CD8+ T cell", "T regulatory cell", "Th1 cell", "Th2 cell", "Th17 cell"],
    "06_ILC": ["Innate lymphoid cell"],
    "07_Chondrocyte": ["Chondrocyte"],
    "08_Myeloid_Mac_DC": [
        "Inflammatory monocyte", "Classical DC subset 1", "Classical DC subset 2", 
        "Interstitial macrophage", "Mature DC subset", "alveolar macrophage", 
        "classical monocyte", "conventional dendritic cell", 
        "lung interstitial macrophage", "non-classical monocyte"
    ],
    "09_Megakaryocyte_NK": ["Megakaryocyte/Platelet", "natural killer cell"],
    "10_Neutrophil": ["neutrophil"],
    "11_Endothelial": [
        "alveolar capillary type 1", "alveolar capillary type 2", "capillary 1", 
        "capillary 2", "arterial endothelial", "endothelial cell of artery", 
        "endothelial cell of respiratory system lymphatic vessel", 
        "endothelial progenitor cell", "vein endothelial", "Pericyte"
    ],
    "12_Mesothelial": ["Mesothelial cell"],
    "13_Ciliated": ["ciliated cell"],
    "14_Secretory": ["secretory cell"],
    "15_Neuroendocrine": ["Deuterosomal cell", "Pulmonary neuroendocrine cell"]
}

# Fix typos in the adata object BEFORE matching
typo_map = {
    "Aveolar type 1 cell": "Alveolar type 1 cell",
    "aveolar macrophage": "alveolar macrophage",
    "aveolar capillary type 1": "alveolar capillary type 1"
}

adata.obs["cell_type_individual"] = adata.obs[cell_column(adata.obs)]
print("Checking and fixing known typos in cell_type_individual column...")
adata.obs['cell_type_individual'] = adata.obs['cell_type_individual'].replace(typo_map)
# If it's a categorical column, we might need to remove unused categories
if pd.api.types.is_categorical_dtype(adata.obs['cell_type_individual']):
    adata.obs['cell_type_individual'] = adata.obs['cell_type_individual'].cat.remove_unused_categories()

ordered_list = []
for major, minors in cell_hierarchy.items():
    ordered_list.append(major)
    ordered_list.extend(minors)

target_genes = ["Has2", "Tgfb1", "Tgfbi"]
require_sections(adata.obs[sample_column(adata.obs)])
if adata.raw is None:
    raise ValueError("The expression heatmap requires the normalized raw matrix.")
valid_genes = list(required_genes(adata.raw.var_names, target_genes).values())

cell_types = adata.obs['cell_type_individual'].unique()

# ==========================================
# 2. Calculate Log2FC (Descriptive statistics per comparison)
# ==========================================
# Standard thresholds for robust analysis
MIN_CELLS = 10         
MIN_EXPR_FRAC = 0.10   
PSEUDO_COUNT = 1e-2    

df_genes = sc.get.obs_df(adata, keys=valid_genes + ['cell_type_individual', GROUP_COL], use_raw=True)
all_stats = []
audit = []

for ctrl_group, targ_group in comparisons:
    print(f"\n=== Calculating expression trends for {', '.join(valid_genes)} ({targ_group} vs {ctrl_group}) ===")
    comp_stats = []
    
    for gene in valid_genes:
        for ct in cell_types:
            ct_data = df_genes[df_genes['cell_type_individual'] == ct]
            
            ctrl_vals_lognorm = ct_data[ct_data[GROUP_COL] == ctrl_group][gene].dropna().values
            targ_vals_lognorm = ct_data[ct_data[GROUP_COL] == targ_group][gene].dropna().values
            
            # Correct negative values to 0 (for scaled data)
            ctrl_vals_lognorm = np.maximum(ctrl_vals_lognorm, 0)
            targ_vals_lognorm = np.maximum(targ_vals_lognorm, 0)
            
            # Revert log-normalization to calculate the raw mean
            ctrl_vals_exp = np.expm1(ctrl_vals_lognorm)
            targ_vals_exp = np.expm1(targ_vals_lognorm)
            
            mean_ctrl = ctrl_vals_exp.mean() if len(ctrl_vals_exp) > 0 else np.nan
            mean_targ = targ_vals_exp.mean() if len(targ_vals_exp) > 0 else np.nan
            
            # Calculate Log2FC
            log2fc = np.nan
            frac_ctrl = (ctrl_vals_lognorm > 0).mean() if len(ctrl_vals_lognorm) > 0 else np.nan
            frac_targ = (targ_vals_lognorm > 0).mean() if len(targ_vals_lognorm) > 0 else np.nan
            
            # Record values only if cell count and expression fraction thresholds are met
            if (len(ctrl_vals_lognorm) >= MIN_CELLS and len(targ_vals_lognorm) >= MIN_CELLS) and \
               (frac_ctrl >= MIN_EXPR_FRAC or frac_targ >= MIN_EXPR_FRAC):
                log2fc = np.log2((mean_targ + PSEUDO_COUNT) / (mean_ctrl + PSEUDO_COUNT))
            
            n_ctrl, n_targ = len(ctrl_vals_lognorm), len(targ_vals_lognorm)
            reason = ""
            if not n_ctrl or not n_targ:
                reason = "no_observations_in_one_or_both_groups"
            elif min(n_ctrl, n_targ) < MIN_CELLS:
                reason = "below_minimum_count"
            elif max(frac_ctrl, frac_targ) < MIN_EXPR_FRAC:
                reason = "below_detection_threshold"
            audit.append(dict(comparison=f"{targ_group}_vs_{ctrl_group}", cell_type=ct, gene=gene,
                              n_control=n_ctrl, n_target=n_targ, log2fc=log2fc,
                              status="not_estimable" if reason else "observed", reason=reason))
            comp_stats.append({
                'Comparison': f"{targ_group}_vs_{ctrl_group}",
                'Cell Type': ct,
                'Gene': gene,
                'Log2FC': log2fc
            })
            
    df_comp = pd.DataFrame(comp_stats)
    # Drop rows with missing values (failed to meet thresholds)
    df_comp = df_comp.dropna(subset=['Log2FC'])
    all_stats.append(df_comp)

# Concatenate all comparison results and output to CSV
df_all_stats = pd.concat(all_stats, ignore_index=True)
pd.DataFrame(audit).to_csv(os.path.join(output_dir, "Expression_Trends_Eligibility.csv"), index=False, na_rep="NA")
csv_path = os.path.join(output_dir, "Expression_Trends_All_Comparisons.csv")
df_all_stats.to_csv(csv_path, index=False, encoding='utf-8-sig')
print(f"\n-> Saved overall Log2FC calculation results to CSV: {csv_path}")

# ==========================================
# 3. Define function to draw and save heatmap
# ==========================================
def draw_and_save_heatmap(df_stats, ctrl, targ, ordered_list):
    actual_cell_types = df_stats['Cell Type'].unique()
    final_order = [ct for ct in ordered_list if ct in actual_cell_types]
    
    plot_data = pd.DataFrame(index=final_order, columns=valid_genes, dtype=float)
    
    for idx, row in df_stats.iterrows():
        ct = row['Cell Type']
        gene = row['Gene']
        if ct not in final_order: continue
        # Input Log2FC values to all relevant cells
        plot_data.loc[ct, gene] = row['Log2FC']

    # Drop rows that are completely NaN
    plot_data = plot_data.dropna(how='all')

    vmin = plot_data.min().min()
    vmax = plot_data.max().max()
    max_abs = max(abs(vmin) if pd.notna(vmin) else 1, abs(vmax) if pd.notna(vmax) else 1, 1.0) 

    fig_width = max(8.0, len(valid_genes) * 1.5 + 4.0)
    fig_height = max(5.0, len(plot_data) * 0.35)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    
    # Set background color for missing data (NaN)
    ax.set_facecolor("lightgray") 

    if plot_data.empty:
        ax.text(0.5, 0.5, "Not estimable: no eligible cell type/gene pairs",
                ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
    else:
        sns.heatmap(plot_data, 
                    cmap="RdBu_r", 
                    vmin=-max_abs, 
                    vmax=max_abs,
                    center=0,
                    square=True,
                    cbar_kws={'label': f'Log2 Fold Change\n({targ} / {ctrl})', 'shrink': 0.5},
                    linewidths=0.5, 
                    linecolor='white',
                    ax=ax)

    plt.title(f"Gene Expression Trends ({targ} vs {ctrl})\n(Colors represent Log2FC)", pad=15)
    plt.ylabel("") 
    plt.yticks(rotation=0)
    plt.tight_layout()

    prefix = f"TrendHeatmap_{targ}_vs_{ctrl}"
    plt.savefig(os.path.join(output_dir, f"{prefix}.pdf"), format='pdf', bbox_inches="tight")
    plt.savefig(os.path.join(output_dir, f"{prefix}.svg"), format='svg', bbox_inches="tight")
    plt.savefig(os.path.join(output_dir, f"{prefix}_300dpi.png"), dpi=300, bbox_inches="tight", facecolor='white')
    
    print(f"-> Heatmap saved ({targ} vs {ctrl}): PDF, SVG, PNG")
    plt.show()

# ==========================================
# 4. Execution
# ==========================================
for ctrl, targ in comparisons:
    comp_name = f"{targ}_vs_{ctrl}"
    df_target_stats = df_all_stats[df_all_stats['Comparison'] == comp_name].copy()
    draw_and_save_heatmap(df_target_stats, ctrl, targ, ordered_list)

print("\n✅ All analyses and file exports completed successfully.")
