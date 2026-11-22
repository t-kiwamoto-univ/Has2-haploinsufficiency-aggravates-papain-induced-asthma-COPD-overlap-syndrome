# Recalculate fibroblast HAS2 / FEV1/FVC colocalization from the archived checkpoints.
# Requires R and coloc 5.2.3. The included map uses 1-based UCSC GRCh38/GRCh37 positions.
run_analysis <- function(eqtl_file, gwas_file, map_file, out_dir, fit = coloc::coloc.abf) {
  eqtl <- as.data.frame(readRDS(eqtl_file))
  gwas <- as.data.frame(readRDS(gwas_file))
  map <- read.delim(map_file, colClasses = "integer")
  stopifnot(!anyDuplicated(map$hg38), !anyDuplicated(map$hg19),
            all(eqtl$chromosome == "8"), all(gwas$CHROM == "8"),
            !anyDuplicated(gwas$pos_key), all(eqtl$position %in% map$hg38))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Keep the source row order to replicate distinct(pos_key_hg19, .keep_all = TRUE).
  eqtl$pos <- map$hg19[match(eqtl$position, map$hg38)]
  eqtl$snp <- paste0("8:", eqtl$pos)
  i <- match(eqtl$snp, gwas$pos_key)
  gw_cols <- c("ID", "Beta_out", "SE_out", "P_value_out", "EAF_out")
  joined <- cbind(eqtl, gwas[i, gw_cols, drop = FALSE])
  joined$MAF_out <- pmin(joined$EAF_out, 1 - joined$EAF_out)
  valid <- with(joined, is.finite(MAF_exp) & MAF_exp > 0 & is.finite(MAF_out) & MAF_out > 0)
  joined <- joined[valid, ]
  legacy <- joined[!duplicated(joined$snp), ]
  has2 <- joined[sub("\\.[0-9]+$", "", joined$gene_id) == "ENSG00000170961", ]
  only_gene_changed <- has2[!duplicated(has2$snp), ]

  # Both alternative alleles at rs60453415 have the same rsID and position. The GWAS
  # checkpoint omits REF/ALT. Discard all ambiguous positions in the corrected analysis.
  duplicate_pos <- duplicated(has2$snp) | duplicated(has2$snp, fromLast = TRUE)
  omitted <- has2[duplicate_pos, c("snp","rsid","ref","alt")]
  corrected <- has2[!duplicate_pos & !is.na(has2$rsid) &
                      !is.na(has2$ID) & has2$rsid == has2$ID, ]
  stopifnot(nrow(corrected) > 0, !anyDuplicated(corrected$snp),
            !anyDuplicated(corrected$rsid), all(corrected$type == "SNP"))
  write.csv(omitted, file.path(out_dir, "ambiguous_alleles_excluded.csv"), row.names = FALSE)
  symbol_count <- as.data.frame(sort(table(legacy$gene_id), decreasing = TRUE))
  names(symbol_count) <- c("gene_id", "number_of_selected_rows")
  write.csv(symbol_count, file.path(out_dir,"original_gene_counts.csv"), row.names = FALSE)

  make_dataset <- function(beta, se, maf, p, n, snp) {
    stopifnot(all(is.finite(beta)), all(is.finite(se) & se > 0),
              all(is.finite(maf) & maf > 0 & maf <= 0.5),
              all(is.finite(p) & p > 0 & p <= 1))
    list(beta=beta, varbeta=se^2, MAF=maf, pvalues=p, N=n, snp=snp, type="quant")
  }
  evaluate <- function(d, ne, ng) {
    exposure <- with(d, make_dataset(Beta_exp, SE_exp, MAF_exp, P_value_exp, ne, snp))
    outcome <- with(d, make_dataset(Beta_out, SE_out, MAF_out, P_value_out, ng, snp))
    fit(exposure, outcome, p1=1e-4, p2=1e-4, p12=1e-5)
  }
  sets <- list(legacy, only_gene_changed, corrected)
  design <- data.frame(
    analysis=c("Original regional rows, first per position", "HAS2 only, original settings",
               "HAS2 only, corrected sample sizes and unambiguous sites"),
    N_eQTL=c(504L, 504L, 483L), N_GWAS=c(400336L, 400336L, 321047L))
  fits <- lapply(seq_along(sets), function(k) evaluate(sets[[k]], design$N_eQTL[k], design$N_GWAS[k]))
  posteriors <- as.data.frame(do.call(rbind, lapply(fits, function(x) x$summary)))
  names(posteriors) <- c("n_snps",paste0("PP.H", 0:4))
  write.csv(cbind(design, posteriors), file.path(out_dir,"coloc_comparison.csv"), row.names=FALSE)
  post <- fits[[3]]$results
  detail <- corrected[, c("snp","pos","position","rsid","gene_id","ref","alt",
                           "P_value_exp","P_value_out","Beta_exp","SE_exp","Beta_out","SE_out")]
  names(detail)[2:3] <- c("hg19_position", "hg38_position")
  detail$SNP.PP.H4 <- post$SNP.PP.H4[match(detail$snp, post$snp)]
  stopifnot(all(is.finite(detail$SNP.PP.H4)), abs(sum(detail$SNP.PP.H4) - 1) < 1e-8)
  write.csv(detail, file.path(out_dir,"corrected_variant_statistics.csv"), row.names=FALSE)
  draw_figure(detail, fits[[3]]$summary, file.path(out_dir, "Figure_6ABC_corrected.pdf"))
}

draw_figure <- function(d, summary, file) {
  pdf(file, width=10.0, height=5.9, useDingbats=FALSE, title="Cultured fibroblast HAS2 and FEV1/FVC")
  on.exit(dev.off())
  layout(matrix(c(1,3,2,3), nrow=2, byrow=TRUE), widths=c(1.42,1))
  par(family="Helvetica", mgp=c(2,0.55,0), tcl=-0.22, las=1, bty="l", cex.axis=0.85)
  pip <- d$SNP.PP.H4
  top <- which.max(pip)
  pal <- hcl.colors(65, "Viridis")
  cols <- pal[1L+floor(64*pip/max(pip))]
  pos <- d$hg19_position/1e6
  a <- -log10(d$P_value_exp)
  b <- -log10(d$P_value_out)
  title_line <- function(label) title(main=label, adj=0, cex.main=0.99, line=0.8)
  highlight <- function(x,y){
    points(x[top], y[top], pch=23, bg="#F2D75A", col="#171717", cex=1.24)
    text(x[top], y[top], labels=d$rsid[top], pos=2, offset=0.65, cex=0.7)
  }
  regional <- function(y, label, show_x) {
    par(mar=c(if(show_x) 3.6 else 1.5,4.3,2.4,1.1))
    plot(pos,y,type="n", xlab=if(show_x) "Chromosome 8 position (Mb, GRCh37)" else "",
         ylab=expression(-log[10](italic(P))), xaxt=if(show_x) "s" else "n")
    abline(v=pos[top], lty=3, col="grey55")
    points(pos,y,pch=16,cex=0.43,col=cols)
    highlight(pos,y)
    title_line(label)
  }
  regional(a, "A   HAS2 expression in cultured skin fibroblasts", FALSE)
  regional(b, "B   FEV1/FVC", TRUE)
  par(mar=c(6.3,4.4,2.4,0.9))
  plot(a,b,type="n",xlab=expression(italic(HAS2)~eQTL~~-log[10](italic(P))),
       ylab=expression("FEV1/FVC GWAS"~~-log[10](italic(P))))
  points(a,b,pch=16,cex=0.45,col=cols)
  highlight(a,b)
  title_line("C   Regional association statistics")
  legend("topright",legend=sprintf("%0.3f",c(0,max(pip)/2,max(pip))),
         col=pal[c(1,33,65)], pch=16, title="Pr(SNP | H4, data)", bty="n",cex=0.73)
  mtext(sprintf("Regional posterior probabilities   H3 %.3f   H4 %.3f",
                summary["PP.H3.abf"],summary["PP.H4.abf"]), side=1,line=4.15,cex=0.76)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 4L) stop("Usage: Rscript recalculate.R EQTL.rds GWAS.rds hg38_hg19.tsv.gz OUTPUT_DIR")
  run_analysis(args[1], args[2], args[3], args[4])
}
