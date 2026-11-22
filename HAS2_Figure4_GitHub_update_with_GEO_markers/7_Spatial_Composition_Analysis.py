# ==========================================
# Spatial Composition Analysis (Safety-First & Robust Version)
# Method: LISA Hotspot Intersection
# Outputs: Stacked bar charts per anatomical section
# ==========================================
import os
from spatial_inputs import cell_column, sample_column
import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
#import matplotlib.subplots as plt_subplots
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patches as mpatches
from scipy.sparse import issparse

# ==========================================
# 0. Path & Data Loading (Reproducibility)
# ==========================================
# Universal relative path for cross-platform reproducibility
root_dir = "./"
file_name = "038-1_annotated_final.h5ad"

# Robust path joining to prevent OS-specific slash conflicts
file_path = os.path.join(root_dir, "data", file_name).replace("\\", "/")

if not os.path.exists(file_path):
    raise FileNotFoundError(f"Data file not found: {file_path}\nPlease ensure the path is correctly mapped.")

print(f"Loading data from: {file_path}")
if 'adata' not in locals():
    adata = sc.read_h5ad(file_path)

# Output directory (renamed to remove 'niche')
output_dir = os.path.join(root_dir, "plots", "microenvironment_composition").replace("\\", "/")
os.makedirs(output_dir, exist_ok=True)

# ==========================================
# 1. Parameter Settings
# ==========================================
BASE_GENE = "Has2"
PARTNER_GENES = ["Macf1", "Il2rb"]
SAMPLE_COL = sample_column(adata.obs)
TARGET_GROUPS = ["WP", "HP"]

# Mathematical constant to prevent zero-division errors during Z-score calculation
EPSILON = 1e-9
# Standard 6-neighbor configuration for hexagonal spatial grids (e.g., Visium)
N_NEIGHBORS = 6

# --- Typo Correction in Cell Types ---
# Fix known typos (e.g., "Aveolar" missing 'l') before processing
typo_map = {
    "Aveolar type 1 cell": "Alveolar type 1 cell",
    "aveolar macrophage": "alveolar macrophage",
    "aveolar capillary type 1": "alveolar capillary type 1"
}
adata.obs["cell_type_individual"] = adata.obs[cell_column(adata.obs)]
adata.obs['cell_type_individual'] = adata.obs['cell_type_individual'].replace(typo_map)
# If categorical, clean up unused categories
if pd.api.types.is_categorical_dtype(adata.obs['cell_type_individual']):
    adata.obs['cell_type_individual'] = adata.obs['cell_type_individual'].cat.remove_unused_categories()

# Extract only target group samples
sub_adata = adata[adata.obs['Group'].isin(TARGET_GROUPS)].copy()
valid_samples = sub_adata.obs[SAMPLE_COL].unique()

# ==========================================
# 2. Robust LISA Hotspot Masking Function
# ==========================================
def calculate_lisa_mask(adata_subset, gene, n_neighbors=N_NEIGHBORS):
    """
    Returns a boolean mask for High-High spatial clusters.
    """
    if adata_subset.raw is not None: 
        expr = adata_subset.raw[:, gene].X
    else: 
        expr = adata_subset[:, gene].X
        
    if issparse(expr): 
        expr = expr.toarray().flatten()
    else: 
        expr = expr.flatten()
    
    expr = np.maximum(expr, 0)
    
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic", n_neighs=n_neighbors)
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0 
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + EPSILON)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + EPSILON)
    
    # Positive Z-score for spot AND lag, PLUS actual expression > 0
    return (z_y > 0) & (z_lag > 0) & (expr > 0)

# ==========================================
# 3. Calculate Compositions per Sample
# ==========================================
print("\n--- Calculating Robust Microenvironment Compositions (LISA Intersections) ---")

def get_microenvironment_composition(partner_gene):
    composition_list = []
    
    for smp in valid_samples:
        adata_smp = sub_adata[sub_adata.obs[SAMPLE_COL] == smp].copy()
        
        # Calculate LISA mask for each sample
        base_mask = calculate_lisa_mask(adata_smp, BASE_GENE)
        partner_mask = calculate_lisa_mask(adata_smp, partner_gene)
        
        # Determine Double Positive (co-detected clusters)
        dp_mask = base_mask & partner_mask
        dp_spots = adata_smp.obs[dp_mask]
        
        if len(dp_spots) == 0:
            print(f"Warning: No {BASE_GENE}+ {partner_gene}+ DP spots found in {smp}.")
            continue
            
        # Count cell types and calculate percentages
        counts = dp_spots['cell_type_individual'].value_counts()
        pcts = (counts / counts.sum()) * 100
        
        for ct, pct in pcts.items():
            if pct > 0:
                group_name = dp_spots['Group'].iloc[0] if not dp_spots.empty else "Unknown"
                composition_list.append({
                    'Sample': smp,
                    'Group': group_name,
                    'Cell_Type': ct,
                    'Percentage': pct
                })
                
    if not composition_list:
        return pd.DataFrame()
        
    df_comp = pd.DataFrame(composition_list)
    # Pivot data for plotting (Index: Sample, Columns: Cell_Type, Values: Percentage)
    pivot_df = df_comp.pivot(index='Sample', columns='Cell_Type', values='Percentage').fillna(0)
    
    # Sort index (WP -> HP) for better visualization
    sorted_index = sorted(pivot_df.index, key=lambda x: ("WP" not in x, x))
    return pivot_df.loc[sorted_index]

macf1_df = get_microenvironment_composition('Macf1')
il2rb_df = get_microenvironment_composition('Il2rb')

# ==========================================
# 4. Visualization: Stacked Bar Charts per Sample
# ==========================================
fig, axes = plt.subplots(1, 2, figsize=(15, 7))

# Build common color palette
all_cell_types = set()
if not macf1_df.empty: all_cell_types.update(macf1_df.columns)
if not il2rb_df.empty: all_cell_types.update(il2rb_df.columns)
all_cell_types = sorted(list(all_cell_types))

cmap = plt.get_cmap("tab20")
color_dict = {ct: cmap(i % 20) for i, ct in enumerate(all_cell_types)}

# Format italic genes for Matplotlib title
base_italic = f"${BASE_GENE}$"
macf1_italic = "$Macf1$"
il2rb_italic = "$Il2rb$"

# Panel A: Has2 + Macf1
if not macf1_df.empty:
    macf1_df.plot(kind='bar', stacked=True, ax=axes[0], 
                  color=[color_dict.get(x) for x in macf1_df.columns], 
                  edgecolor='black', linewidth=0.5, legend=False)
    # Applied Italics and "Microenvironment" instead of "Niche"
    axes[0].set_title(f'A. Cell Types in {base_italic}+ {macf1_italic}+ Microenvironment', fontsize=14, fontweight='bold')
    axes[0].set_ylabel('Percentage (%)', fontsize=12)
    axes[0].set_xlabel('Anatomical Replicates (n=2 per group)', fontsize=12)
    axes[0].tick_params(axis='x', rotation=45)

# Panel B: Has2 + Il2rb
if not il2rb_df.empty:
    il2rb_df.plot(kind='bar', stacked=True, ax=axes[1], 
                  color=[color_dict.get(x) for x in il2rb_df.columns], 
                  edgecolor='black', linewidth=0.5, legend=False)
    # Applied Italics and "Microenvironment" instead of "Niche"
    axes[1].set_title(f'B. Cell Types in {base_italic}+ {il2rb_italic}+ Microenvironment', fontsize=14, fontweight='bold')
    axes[1].set_ylabel('Percentage (%)', fontsize=12)
    axes[1].set_xlabel('Anatomical Replicates (n=2 per group)', fontsize=12)
    axes[1].tick_params(axis='x', rotation=45)

# Add common legend
if all_cell_types:
    handles = [mpatches.Patch(color=color_dict[ct], label=ct, ec="black", lw=0.5) for ct in all_cell_types]
    fig.legend(handles=handles, title='Cell Type', bbox_to_anchor=(1.02, 0.9), loc='upper left', fontsize=10, title_fontsize=11)

plt.tight_layout()

# Save images (Renamed outputs to remove 'Niche')
pdf_path = os.path.join(output_dir, f"{BASE_GENE}_Microenv_Composition.pdf").replace("\\", "/")
png_path = os.path.join(output_dir, f"{BASE_GENE}_Microenv_Composition_300dpi.png").replace("\\", "/")
plt.savefig(pdf_path, format='pdf', bbox_inches="tight")
plt.savefig(png_path, dpi=300, bbox_inches="tight", facecolor='white')
print(f"\n-> Plots saved to: {pdf_path}")
plt.show()

# ==========================================
# 5. Descriptive Top 5 Changes (Group Mean)
# ==========================================
def print_descriptive_changes(pivot_df, title, top_n=5):
    if pivot_df.empty: return
    
    # Calculate mean percentage per group (as a descriptive summary only)
    wp_samples = [s for s in pivot_df.index if "WP" in s]
    hp_samples = [s for s in pivot_df.index if "HP" in s]
    
    if not wp_samples or not hp_samples: return
    
    wp_mean = pivot_df.loc[wp_samples].mean()
    hp_mean = pivot_df.loc[hp_samples].mean()
    
    diff = (hp_mean - wp_mean).dropna()
    
    increases = diff[diff > 0].sort_values(ascending=False).head(top_n)
    decreases = diff[diff < 0].sort_values(ascending=True).head(top_n)

    print(f"\n==========================================")
    print(f" {title}: Descriptive Trends (Mean HP - Mean WP)")
    print(f"==========================================")
    
    print("[Increased Cell Types (Top 5)]")
    for ct, val in increases.items():
        print(f"  {ct}: +{val:.2f} pt (WP {wp_mean[ct]:.2f}% -> HP {hp_mean[ct]:.2f}%)")

    print("\n[Decreased Cell Types (Top 5)]")
    for ct, val in decreases.items():
        print(f"  {ct}: {val:.2f} pt (WP {wp_mean[ct]:.2f}% -> HP {hp_mean[ct]:.2f}%)")

# Updated log prints to use "Microenvironment"
print_descriptive_changes(macf1_df, f"{BASE_GENE}+ Macf1+ Microenvironment")
print_descriptive_changes(il2rb_df, f"{BASE_GENE}+ Il2rb+ Microenvironment")
