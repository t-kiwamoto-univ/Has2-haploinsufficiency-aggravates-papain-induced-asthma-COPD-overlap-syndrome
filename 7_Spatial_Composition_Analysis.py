# ==========================================
# Spatial Composition Analysis (Safety-First & Robust Version)
# Method: LISA Hotspot Intersection
# Outputs: Stacked bar charts per anatomical section
# ==========================================
import os
from spatial_inputs import (STUDY_SECTIONS, cell_column, expression_source, required_genes,
                            require_sections, sample_column)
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
valid_samples = [s for s in STUDY_SECTIONS if any(g in s for g in TARGET_GROUPS)]
require_sections(sub_adata.obs[SAMPLE_COL], valid_samples)
features = required_genes(expression_source(sub_adata).var_names, [BASE_GENE, *PARTNER_GENES])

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

region_records = []


def get_microenvironment_composition(partner_gene):
    rows = {}
    for smp in valid_samples:
        section = sub_adata[sub_adata.obs[SAMPLE_COL] == smp].copy()
        base_mask = calculate_lisa_mask(section, features[BASE_GENE])
        partner_mask = calculate_lisa_mask(section, features[partner_gene])
        region = section.obs.loc[base_mask & partner_mask, 'cell_type_individual']
        n = len(region)
        region_records.append(dict(section=smp, partner=partner_gene, n_section=section.n_obs,
                                   n_has2_high_high=int(base_mask.sum()),
                                   n_partner_high_high=int(partner_mask.sum()), n_region=n,
                                   status="observed" if n else "not_estimable",
                                   reason="" if n else "no_double_high_high_observations"))
        if n:
            counts = region.value_counts()
            rows[smp] = (counts[counts > 0] / n * 100).to_dict()

    # Zeros apply only to unrepresented cell types in an observed region.
    # Adding the empty sections after filling those zeros keeps their values missing.
    composition = pd.DataFrame.from_dict(rows, orient="index").fillna(0.0)
    if composition.shape[1] == 0:
        composition = pd.DataFrame(columns=sorted(sub_adata.obs["cell_type_individual"].unique()),
                                   dtype=float)
    composition = composition.reindex(index=valid_samples, columns=sorted(composition.columns))
    composition.index.name = "Sample"
    composition.to_csv(os.path.join(output_dir, f"Has2_{partner_gene}_Composition.csv"), na_rep="NA")
    return composition


macf1_df = get_microenvironment_composition("Macf1")
il2rb_df = get_microenvironment_composition("Il2rb")
pd.DataFrame(region_records).to_csv(os.path.join(output_dir, "Has2_Microenv_Regions.csv"), index=False)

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

for ax, label, partner, frame in zip(axes, ("A", "B"), PARTNER_GENES, (macf1_df, il2rb_df)):
    frame.plot(kind="bar", stacked=True, ax=ax, color=[color_dict[ct] for ct in frame.columns],
               edgecolor="black", linewidth=0.5, legend=False)
    for pos in np.flatnonzero(frame.isna().all(axis=1)):
        ax.text(pos, 0.45, "Not estimable\n0 observations", ha="center", va="center",
                transform=ax.get_xaxis_transform(), fontsize=8)
    ax.set_title(f"{label}. Cell Types in {base_italic}+ ${partner}$+ Microenvironment",
                 fontsize=14, fontweight="bold")
    ax.set_ylabel("Percentage (%)", fontsize=12)
    ax.set_xlabel("Left and right lung sections (one mouse per group)", fontsize=12)
    ax.tick_params(axis="x", rotation=45)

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
    
    if pivot_df.isna().any().any():
        print(f"{title}: group comparison not estimable (empty region in a required section).")
        return
    wp_mean = pivot_df.loc[wp_samples].mean(skipna=False)
    hp_mean = pivot_df.loc[hp_samples].mean(skipna=False)
    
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
