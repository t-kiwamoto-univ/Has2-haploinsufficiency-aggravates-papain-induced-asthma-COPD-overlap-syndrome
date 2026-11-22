# Reproduce Figure 6D–E from the archived MR results

Run these commands from the HAS2_analysis_2026 repository root after placing this figure6de directory beside figure6abc. The existing Figure 6A–C workflow supplies the upper panels. If that PNG already exists, start with the second command.

```sh
Rscript --vanilla Fig6ABC_coloc.r results/figure6abc
python figure6de/extract_estimates.py results/figure6de/figure6de_estimates.csv
python figure6de/plot_figure6.py results/figure6abc/Figure_6ABC_manuscript.png results/figure6de/figure6de_estimates.csv results/figure6de/Figure_6_revised.png
```

The extraction script uses Python 3.8+ and its standard library. The submitted plotting script uses Matplotlib and Pillow. For pixel-level reproduction, use the rendering environment recorded in Fig6ABC_coloc.md.

HAS2_All_Outcomes_with_F_stat_final.csv is the author-supplied MR results export. It contains 66 single-instrument Wald estimates across 35 GWAS datasets. The five columns in panels.csv specify panel, tissue, display label, GWAS ID, and plotting scale. They also specify manuscript row order. The extraction script joins on tissue and GWAS ID, reads b, se, and pval from the original export, and requires one qualifying record per requested estimate.

The renderer displays the coefficient and its normal-approximation 95% interval on the source scale for lung function and idiopathic pulmonary fibrosis. It exponentiates the coefficient and interval for the outcomes displayed as odds ratios. The original export also contains exponentiated columns for quantitative outcomes. The renderer reads b and se for all panels.

## Verification and scope

All 14 selected coefficients, 14 standard errors, and 14 P values exactly matched the submitted figure6de_estimates.csv at the precision stored in both files. Combining these extracted estimates with the validated A–C panels reproduced every RGB pixel of Figure 6 embedded in manuscript v15 (3472 × 4775). This checks the path from the MR results export to the manuscript figure. The archived results export records Wald estimates and omits the per-SNP exposure and outcome coefficients and allele information needed to repeat harmonization and estimation.
