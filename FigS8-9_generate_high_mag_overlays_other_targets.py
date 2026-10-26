# ==============================================================================
# Script: 3_generate_high_mag_overlays_other_targets.py
# Objective: Generate high-magnification spatial merged overlays for Mmp9 and Clec10a
#            to demonstrate co-localization with Has2. (Response to Editor's Request)
# Output: Supplementary Figures S8 and S9 (PDF/PNG format).
# ==============================================================================

import os
import sys
import scanpy as sc
import numpy as np
import scipy.sparse as sp
import matplotlib.pyplot as plt

def get_normalized_expr(adata_crop, gene):
    """
    Extracts and min-max normalizes gene expression for spatial visualization.
    Filters out background noise to produce clean signal overlays.
    """
    var_names = adata_crop.raw.var_names if adata_crop.raw is not None else adata_crop.var_names
    matches = [v for v in var_names if v.upper() == gene.upper()]
    
    if not matches: 
        return np.zeros(adata_crop.n_obs)
        
    expr = adata_crop.raw[:, matches[0]].X if adata_crop.raw is not None else adata_crop[:, matches[0]].X
    
    if sp.issparse(expr): 
        expr = expr.toarray().flatten()
    else: 
        expr = expr.flatten()
        
    expr = np.maximum(expr, 0)
    if expr.max() > 0: 
        expr = expr / expr.max()
        
    return expr

def main():
    # ==========================================
    # 1. Path Configuration (Cross-platform relative paths)
    # ==========================================
    root_dir = "./data"
    data_path = os.path.join(root_dir, "038-1_annotated_final.h5ad")
    out_dir = os.path.join(root_dir, "Spatial_Feature_Plots")
    os.makedirs(out_dir, exist_ok=True)
    
    SAMPLE_COL = 'sample'

    print(f"Loading data from: {data_path} ...")
    try:
        adata = sc.read_h5ad(data_path)
        print("Loading complete.")
    except FileNotFoundError:
        print(f"Error: Data file not found at {data_path}. Please ensure the .h5ad file is placed in the './data' directory.")
        sys.exit(1)

    # ==========================================
    # 2. Define Targets and Anatomical Regions of Interest (ROIs)
    # ==========================================
    # Targets requested by the Editor
    additional_targets = [
        {'gene': 'Mmp9', 'fig_name': 'Supplementary_Figure_S8_Mmp9_Overlays'},
        {'gene': 'Clec10a', 'fig_name': 'Supplementary_Figure_S9_Clec10a_Overlays'}
    ]

    # ROIs kept identical to Supplementary Figure S7 to maintain anatomical consistency
    crop_regions = [
        {'smp': '250603WC1L', 'group': 'WT-PBS', 'name': 'Peribronchial', 'x': [1100, 1350], 'y': [500, 750], 'marker': 'Scgb1a1'},
        {'smp': '250603WC1L', 'group': 'WT-PBS', 'name': 'Alveolar', 'x': [250, 500], 'y': [1250, 1500], 'marker': 'Sftpa1'},
        {'smp': '250603WP1R', 'group': 'WT-Papain', 'name': 'Peribronchial', 'x': [1750, 2000], 'y': [250, 500], 'marker': 'Scgb1a1'},
        {'smp': '250603WP1R', 'group': 'WT-Papain', 'name': 'Alveolar', 'x': [850, 1100], 'y': [900, 1150], 'marker': 'Sftpa1'},
        {'smp': '250603HP1L', 'group': 'Has2+/- Papain', 'name': 'Peribronchial', 'x': [300, 550], 'y': [950, 1200], 'marker': 'Scgb1a1'},
        {'smp': '250603HP1L', 'group': 'Has2+/- Papain', 'name': 'Alveolar', 'x': [1500, 1750], 'y': [250, 500], 'marker': 'Sftpa1'}
    ]

    ZOOM_DOT_SIZE = 80
    EXPR_THRESHOLD = 0.1 # Background noise filtering threshold

    # ==========================================
    # 3. Plotting Configuration & Execution
    # ==========================================
    for target in additional_targets:
        target_gene = target['gene']
        print(f"\n--- Generating High-Magnification Overlays for {target_gene} ---")
        
        fig, axes = plt.subplots(len(crop_regions), 4, figsize=(20, 5 * len(crop_regions)))
        fig.suptitle(f'High-Magnification Spatial Dynamics: Has2 and {target_gene} Co-localization', 
                     fontsize=24, fontweight='bold', y=1.02)

        for i, region in enumerate(crop_regions):
            smp = region['smp']
            adata_smp = adata[adata.obs[SAMPLE_COL] == smp].copy()
            coords = adata_smp.obsm['spatial']
            
            # Crop to the specified bounding box
            mask_box = (coords[:, 0] >= region['x'][0]) & (coords[:, 0] <= region['x'][1]) & \
                       (coords[:, 1] >= region['y'][0]) & (coords[:, 1] <= region['y'][1])
            adata_crop = adata_smp[mask_box].copy()
            crop_coords = adata_crop.obsm['spatial']
            
            # Retrieve normalized gene expressions
            expr_struct = get_normalized_expr(adata_crop, region['marker'])
            expr_has2 = get_normalized_expr(adata_crop, 'Has2')
            expr_target = get_normalized_expr(adata_crop, target_gene)
            
            mask_struct = expr_struct > EXPR_THRESHOLD
            mask_has2 = expr_has2 > EXPR_THRESHOLD
            mask_target = expr_target > EXPR_THRESHOLD
            
            def plot_background(ax):
                ax.scatter(crop_coords[:, 0], crop_coords[:, 1], color='#e0e0e0', s=ZOOM_DOT_SIZE*0.5, alpha=0.5)
                ax.axis('off')

            # Col 0: Anatomical Marker
            ax = axes[i, 0]
            plot_background(ax)
            ax.scatter(crop_coords[mask_struct, 0], crop_coords[mask_struct, 1], c=expr_struct[mask_struct], cmap='Blues', s=ZOOM_DOT_SIZE, alpha=0.8)
            ax.set_title(f"Anatomical Marker: {region['marker']}", fontweight='bold', fontsize=16)
            ax.text(-0.1, 0.5, f"{region['group']}\n[{region['name']}]", transform=ax.transAxes, 
                    fontsize=16, fontweight='bold', va='center', ha='right', rotation=90)

            # Col 1: Has2
            ax = axes[i, 1]
            plot_background(ax)
            ax.scatter(crop_coords[mask_has2, 0], crop_coords[mask_has2, 1], c=expr_has2[mask_has2], cmap='Greens', s=ZOOM_DOT_SIZE, alpha=0.8)
            ax.set_title('Has2', fontweight='bold', fontsize=16)

            # Col 2: Target Gene (Mmp9 or Clec10a)
            ax = axes[i, 2]
            plot_background(ax)
            ax.scatter(crop_coords[mask_target, 0], crop_coords[mask_target, 1], c=expr_target[mask_target], cmap='Reds', s=ZOOM_DOT_SIZE, alpha=0.8)
            ax.set_title(target_gene, fontweight='bold', fontsize=16)

            # Col 3: Merged Overlay
            ax = axes[i, 3]
            plot_background(ax)
            
            # Layering structures
            ax.scatter(crop_coords[mask_struct, 0], crop_coords[mask_struct, 1], color='#1f77b4', s=ZOOM_DOT_SIZE, alpha=0.4, label=region['marker'])
            ax.scatter(crop_coords[mask_has2, 0], crop_coords[mask_has2, 1], color='#2ca02c', s=ZOOM_DOT_SIZE, alpha=0.5, label='Has2')
            ax.scatter(crop_coords[mask_target, 0], crop_coords[mask_target, 1], color='#d62728', s=ZOOM_DOT_SIZE, alpha=0.5, label=target_gene)
            
            # Highlight Co-localization
            mask_co = mask_has2 & mask_target
            if np.any(mask_co):
                ax.scatter(crop_coords[mask_co, 0], crop_coords[mask_co, 1], color='#ffff00', edgecolors='black', 
                           linewidths=1, s=ZOOM_DOT_SIZE*1.5, alpha=1.0, zorder=5, label=f'Has2+{target_gene} Coloc')
                
            ax.set_title('Merged Overlay', fontweight='bold', fontsize=16)
            
            if i == 0: 
                ax.legend(loc='upper right', bbox_to_anchor=(1.45, 1.05), fontsize=12, markerscale=1.5)

        # ==========================================
        # 4. Save Outputs
        # ==========================================
        plt.tight_layout()
        png_out = os.path.join(out_dir, f"{target['fig_name']}.png")
        pdf_out = os.path.join(out_dir, f"{target['fig_name']}.pdf")
        
        plt.savefig(png_out, dpi=300, bbox_inches="tight", facecolor='white')
        plt.savefig(pdf_out, format='pdf', bbox_inches="tight")
        print(f"📁 Plots successfully saved to: {out_dir}")

if __name__ == "__main__":
    main()