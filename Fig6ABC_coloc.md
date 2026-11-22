[Fig6ABC_coloc.md](https://github.com/user-attachments/files/35226387/Fig6ABC_coloc.md)
# Reproduce Figure 6A–C and the fibroblast row of Table S8

The analysis compares cultured skin fibroblast *HAS2* expression with FEV1/FVC
(GCST007431). Under the single-causal-variant model, the regional data favor
distinct variants for the two traits (H3). The colors in the figure show the
posterior probability for each variant **conditional on H4**. The diamond
identifies rs4349988 (conditional probability 0.038).

## Run from the repository root

The submitted calculation used R 4.5.0 and coloc 5.2.3. The manuscript renderer
used Python 3.12.14, numpy 2.3.5, pandas 2.2.3, matplotlib 3.10.8 and Pillow
13.0.0. See [R session information](figure6abc/sessionInfo.txt). The inputs are
included, so installed dependencies suffice for an offline run.

```sh
Rscript --vanilla Fig6ABC_coloc.r results/figure6abc
```

Choose a new or empty output directory. The command runs the submitted
[calculation](figure6abc/recalculate.R), writes the four CSVs and a diagnostic
PDF, renders the [manuscript panels](figure6abc/plot_manuscript_panels.py)
as `Figure_6ABC_manuscript.png`, and checks the Table S8 values. The launcher
uses the interpreter specified by the PYTHON environment variable when set,
otherwise it looks for python3 and then python on PATH.

For the pixel-level check in the recorded environment, run:

```sh
python figure6abc/verify.py results/figure6abc --exact-pixels
```

For plotting only, with no R installation, render the supplied variant statistics:

```sh
python figure6abc/plot_manuscript_panels.py figure6abc/reference/corrected_variant_statistics.csv Figure_6ABC_manuscript.png
```

This plotting-only command starts after colocalization. The diagnostic PDF and
the submitted PNG have different layouts.

## Data and interpretation

The eQTL input is from the eQTL Catalogue GTEx v8 cultured-fibroblast regional
file. The separate GTEx Portal v10 export was used for MR instrument selection
([source records](figure6abc/eqtl_sources.tsv)). The coordinate map in
`figure6abc/inputs/` converts 1-based GRCh38 positions to GRCh37. For the
revised estimate, filter ENSG00000170961 before removing duplicate loci,
match position and rsID, and exclude the ambiguous multiallelic locus
rs60453415. Both traits are quantitative, with N = 483 and N = 321,047
respectively. Per-variant priors are p1 = p2 = 0.0001 and p12 = 0.00001.

`coloc_comparison.csv` includes two historical fits for tracing the correction.
The row used for Table S8 is identified by its analysis name,
`HAS2 only, corrected sample sizes and unambiguous sites`. Only this fit supplies
the variant statistics for the manuscript panels. Table S8 reports:

| Shared variants | PP.H0 | PP.H1 | PP.H2 | PP.H3 | PP.H4 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,847 | <0.001 | <0.001 | 0.002 | 0.935 | 0.062 |

The unrounded estimate is available in the [archived results](figure6abc/reference/coloc_comparison.csv).
This workflow covers Figure 6A–C and the fibroblast colocalization row of
Table S8. It does not calculate skeletal-muscle colocalization or MR estimates.
