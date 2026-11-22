# ==========================================
# Spatial Codetection Proof for Target Genes
# Map spatial RNA co-detection across the left and right lung sections from each mouse.
# Sections are ordered by group: WT-PBS, WT-papain and Has2+/−-papain (one mouse per group).
# ==========================================
import os
from spatial_inputs import expression_source, required_genes, require_sections, sample_column
import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt

# ==========================================
# 1. Path setup and data loading
# ==========================================
# Define relative paths for cross-platform reproducibility
root_dir = "./data/"
out_dir = os.path.join(root_dir, "Spatial_Feature_Plots")
os.makedirs(out_dir, exist_ok=True)

# Specify data path
data_path = os.path.join(root_dir, "038-1_annotated_final.h5ad")

if 'adata' not in locals():
    print(f"Loading data from: {data_path}")
    adata = sc.read_h5ad(data_path)

# --- FAILSAFE: Clear unstructured metadata to prevent anndata version conflicts ---
if hasattr(adata, 'uns'):
    adata.uns.clear()
    print("Cleared .uns metadata to prevent version compatibility issues.")

# ==========================================
# 2. Parameter setup (Core genes and visuals)
# ==========================================
LISA_GENE = 'Has2'
SAMPLE_COL = sample_column(adata.obs)
DOT_SIZE = 20  # Point size for spatial scatter plots

# Select core genes based on top signals
TARGET_FEATURES = ['S100a9', 'Mmp9', 'Clec10a'] 

# [IMPORTANT] Strict sample ordering to ensure objectivity and reproducibility
TARGET_ORDER = [
    '250603WC1L', '250603WC1R',
    '250603WP1L', '250603WP1R',
    '250603HP1L', '250603HP1R'
]

# ==========================================
# 3. Define LISA Mask function (Robust calculation of spatial autocorrelation)
# ==========================================
def calculate_lisa_mask(adata_subset, gene):
    expr = expression_source(adata_subset)[:, gene].X

    if sp.issparse(expr): expr = expr.toarray().flatten()
    else: expr = expr.flatten()
    
    expr = np.maximum(expr, 0)
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic")
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0 
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    
    # 1e-9 added to standard deviation to prevent zero-division errors
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + 1e-9)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + 1e-9)
    
    return (z_y > 0) & (z_lag > 0) & (expr > 0)

# ==========================================
# 4. Strict LISA annotation for all 6 samples
# ==========================================
print(f"--- Calculating {LISA_GENE} High-High Cluster for 6 anatomically ordered samples ---")
adata.obs[f'{LISA_GENE}_Cluster'] = 'Non-Cluster'

require_sections(adata.obs[SAMPLE_COL], TARGET_ORDER)
resolved = required_genes(expression_source(adata).var_names, [LISA_GENE, *TARGET_FEATURES])
region_counts = []

for smp in TARGET_ORDER:
    smp_mask = adata.obs[SAMPLE_COL] == smp
    adata_smp = adata[smp_mask].copy()
    hh_mask = calculate_lisa_mask(adata_smp, resolved[LISA_GENE])
    count = int(hh_mask.sum())
    region_counts.append(dict(section=smp, n_section=adata_smp.n_obs, n_region=count,
                              status="observed" if count else "not_estimable",
                              reason="" if count else "no_Has2_high_high_observations"))

    
    # Apply results to original adata (Changed Niche to Cluster)
    adata.obs.loc[smp_mask, f'{LISA_GENE}_Cluster'] = np.where(hh_mask, 'High-High Cluster', 'Non-Cluster')

# Convert to categorical variable for plotting
adata.obs[f'{LISA_GENE}_Cluster'] = pd.Categorical(
    adata.obs[f'{LISA_GENE}_Cluster'], 
    categories=['Non-Cluster', 'High-High Cluster'], 
    ordered=True
)

# Determine columns to plot (Cluster + core gene + target genes)
features_to_plot = [f'{LISA_GENE}_Cluster', *resolved.values()]
pd.DataFrame(region_counts).to_csv(os.path.join(out_dir, "Figure3_Has2_region_counts.csv"), index=False)

# ==========================================
# 5. Multi-panel spatial plot per sample (Comprehensive mapping)
# ==========================================
print(f"--- Plotting Spatial Features: {features_to_plot} ---")

n_samples = len(TARGET_ORDER)
n_features = len(features_to_plot)

# Build canvas (Rows: 6 Samples, Columns: Genes/Cluster)
fig, axes = plt.subplots(n_samples, n_features, figsize=(4 * n_features, 4 * n_samples))
section_label = "Six lung sections from three mice (one mouse per group, left and right lungs)"
fig.suptitle(f"Spatial RNA co-detection within the ${LISA_GENE}$-associated microenvironment\n{section_label}",
             fontsize=22, fontweight='bold', y=1.01)

for i, smp in enumerate(TARGET_ORDER):
    adata_smp = adata[adata.obs[SAMPLE_COL] == smp]
    
    # Automatically determine group name from sample ID and format with Italics
    if "WC" in smp:
        group_name = "WT-PBS"
    elif "WP" in smp:
        group_name = "WT-Papain"
    elif "HP" in smp:
        group_name = "$Has2^{+/-}$-Papain"
    else:
        group_name = "Unknown"
    
    for j, feature in enumerate(features_to_plot):
        ax = axes[i, j]
        
        # Force size application using sc.pl.embedding
        if feature == f'{LISA_GENE}_Cluster':
            palette = {'Non-Cluster': '#e0e0e0', 'High-High Cluster': '#d62728'}
            sc.pl.embedding(adata_smp, basis='spatial', color=feature, ax=ax, show=False, title='', 
                            palette=palette, size=DOT_SIZE, frameon=False, legend_loc=None)
            if region_counts[i]["n_region"] == 0:
                ax.text(0.5, 0.03, "No Has2 High–High observations within this section",
                        ha="center", va="bottom", transform=ax.transAxes)

        else:
            sc.pl.embedding(adata_smp, basis='spatial', color=feature, ax=ax, show=False, title='', 
                            cmap='Reds', size=DOT_SIZE, frameon=False, vmin=0, colorbar_loc=None)
            
        # Set titles (Top row only) with Italics
        if i == 0:
            if feature == f'{LISA_GENE}_Cluster':
                title_text = f"${LISA_GENE}$ LISA Cluster"
            else:
                title_text = f"${feature}$"
            ax.set_title(title_text, fontsize=16, fontweight='bold', pad=15)
            
        # Set row labels (Group and sample name on the leftmost column)
        if j == 0:
            ax.text(-0.15, 0.5, f"{group_name}\n({smp})", transform=ax.transAxes, 
                    fontsize=14, fontweight='bold', va='center', ha='right', rotation=90)
        
        # Note: ax.invert_yaxis() is omitted to prevent upside-down images

plt.tight_layout()

# Save plots (Renamed to remove 'Colocalization' and 'ProfibroticHub')
png_path = os.path.join(out_dir, "Spatial_Codetection_Proof_All6Samples.png")
pdf_path = os.path.join(out_dir, "Spatial_Codetection_Proof_All6Samples.pdf")
plt.savefig(png_path, dpi=300, bbox_inches="tight", facecolor='white')
plt.savefig(pdf_path, format='pdf', bbox_inches="tight")
print(f"📁 Plots successfully saved to: {png_path}")

plt.show()
