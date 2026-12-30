#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
library(susieR)
loc <- file.path(args[[1]], "loci/mean_platelet_volume_chr11_1_1196944")
dat <- read.delim(file.path(loc, "summary.tsv"))
p <- nrow(dat)
R <- matrix(scan(file.path(loc, "ld.ld"), quiet=TRUE), p, p, byrow=TRUE)
cat("Largest absolute GWAS Z scores:\n")
print(head(dat[order(-abs(dat$z)), c("rsid", "position", "allele1", "allele2", "beta", "se", "z")], 10))
k <- kriging_rss(dat$z, R, n=408112)
cat("Diagnostic fields:\n")
print(names(k))
out <- k$conditional_dist
if (!is.null(out)) {
  out <- cbind(rsid=dat$rsid, position=dat$position, out)
  write.table(out, file.path(loc, "mpv_rss_conditional_diagnostic.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  if ("logLR" %in% colnames(out)) out <- out[order(-out$logLR), ]
  cat("Top conditional mismatch diagnostics (review, not automatic SNP removal):\n")
  print(head(out, 15))
}
