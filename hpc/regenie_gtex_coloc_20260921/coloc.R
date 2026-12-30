#!/usr/bin/env Rscript
# Official coloc implementation; regional tables stay on HPC.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- args[[1]]
trait <- args[[2]]
suppressPackageStartupMessages(library(coloc))
read_tsv <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
pairs <- read_tsv(file.path(root, "metadata/pairs.tsv"))
queries <- read_tsv(file.path(root, "metadata/queries.tsv"))
gwas <- read_tsv(gzfile(file.path(root, "gwas", paste0(trait, ".tsv.gz"))))
stopifnot(!anyDuplicated(gwas$key))
outdir <- file.path(root, "results", trait)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(outdir, "success"))) quit(status = 0)

# This is coloc's through-origin sdY estimator, generalized explicitly to
# observed per-variant sample sizes instead of substituting one fixed N.
estimate_sd <- function(d) {
  x <- 1 / d$se^2
  y <- 2 * d$n * d$maf * (1-d$maf)
  scale <- max(x)
  slope <- sum((x/scale) * y) / sum((x/scale)^2) / scale
  if (!is.finite(slope) || slope <= 0) stop("Invalid sdY estimate")
  sqrt(slope)
}

tables <- list()
candidate_tables <- list()
details_connection <- gzfile(file.path(outdir, "shared_variant_details.tsv.gz"), "wt")
detail_header <- TRUE
for (i in seq_len(nrow(queries))) {
  query <- queries[i, ]
  eqtl_path <- file.path(root, "eqtl", paste0(query$locus, "__", query$tissue, ".tsv.gz"))
  if (!file.exists(eqtl_path)) stop(paste("Missing eQTL input:", eqtl_path))
  eqtls <- read_tsv(gzfile(eqtl_path))
  locus_pairs <- pairs[pairs$locus == query$locus, ]
  for (gene_id in unique(locus_pairs$gene_id)) {
    targets <- locus_pairs[locus_pairs$gene_id == gene_id, ]
    for (window in c(500000, 1000000)) {
      start <- max(1, query$center-window)
      end <- query$center+window
      eqtl <- eqtls[eqtls$gene_id == gene_id & eqtls$normalized_pos >= start & eqtls$normalized_pos <= end, ]
      g <- gwas[gwas$chrom == query$chrom & gwas$normalized_pos >= start & gwas$normalized_pos <= end, ]
      stopifnot(!anyDuplicated(eqtl$key), !anyDuplicated(g$key))
      merged <- merge(g, eqtl, by = "key", suffixes = c(".gwas", ".eqtl"))
      id <- paste(trait, query$locus, gene_id, query$tissue, window, sep = "__")
      base <- data.frame(
        comparison_id=id, trait=trait, locus=query$locus, gene=targets$gene[[1]], gene_id=gene_id,
        tissue=query$tissue, half_window_bp=window, region_start=start, region_end=end,
        n_gwas=nrow(g), n_eqtl=nrow(eqtl), n_common=nrow(merged),
        eqtl_coverage=if(nrow(eqtl)) nrow(merged)/nrow(eqtl) else NA_real_,
        gwas_coverage=if(nrow(g)) nrow(merged)/nrow(g) else NA_real_,
        gwas_sdY=NA_real_, eqtl_sdY=NA_real_,
        gwas_n_min=if(nrow(g)) min(g$n) else NA_real_,
        gwas_n_max=if(nrow(g)) max(g$n) else NA_real_,
        eqtl_n_min=if(nrow(eqtl)) min(eqtl$n) else NA_real_,
        eqtl_n_max=if(nrow(eqtl)) max(eqtl$n) else NA_real_,
        minimum_gwas_p=NA_real_, minimum_eqtl_p=NA_real_,
        PP.H0=NA_real_, PP.H1=NA_real_, PP.H2=NA_real_, PP.H3=NA_real_, PP.H4=NA_real_,
        effective_p1=NA_real_, effective_p2=NA_real_, effective_p12=NA_real_,
        effective_conservative_p12=NA_real_, effective_liberal_p12=NA_real_,
        prior_adjustment=NA,
        H4_p12_1e_6=NA_real_, H4_p12_1e_4=NA_real_, H4_over_H3_H4=NA_real_,
        top_shared_key="", top_shared_rsid="", top_shared_conditional_posterior=NA_real_,
        shared_cs95_size=NA_integer_, status="tested", warnings="", stringsAsFactors=FALSE)
      if (nrow(eqtl) == 0) base$status <- "no_valid_eqtl_rows_in_window"
      else if (nrow(merged) < 50) base$status <- "insufficient_shared_variants"
      result <- NULL
      if (base$status == "tested") {
        base$gwas_sdY <- estimate_sd(g)
        base$eqtl_sdY <- estimate_sd(eqtl)
        base$minimum_gwas_p <- min(2*pnorm(-abs(merged$beta.gwas/merged$se.gwas)))
        base$minimum_eqtl_p <- min(2*pnorm(-abs(merged$beta.eqtl/merged$se.eqtl)))
        dataset1 <- list(beta=merged$beta.gwas, varbeta=merged$se.gwas^2,
                         snp=merged$key, type="quant", sdY=base$gwas_sdY,
                         N=median(merged$n.gwas))
        dataset2 <- list(beta=merged$beta.eqtl, varbeta=merged$se.eqtl^2,
                         snp=merged$key, type="quant", sdY=base$eqtl_sdY,
                         N=median(merged$n.eqtl))
        warnings <- character()
        fits <- lapply(c(1e-6, 1e-5, 1e-4), function(prior) {
          value <- NULL
          invisible(capture.output(value <- withCallingHandlers(
            coloc.abf(dataset1, dataset2, p1=1e-4, p2=1e-4, p12=prior),
            warning=function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")}
          )))
          value
        })
        result <- fits[[2]]
        base$effective_p1 <- unname(result$priors[["p1"]])
        base$effective_p2 <- unname(result$priors[["p2"]])
        base$effective_p12 <- unname(result$priors[["p12"]])
        base$effective_conservative_p12 <- unname(fits[[1]]$priors[["p12"]])
        base$effective_liberal_p12 <- unname(fits[[3]]$priors[["p12"]])
        base$prior_adjustment <- any(abs(c(base$effective_p1, base$effective_p2, base$effective_p12,
          base$effective_conservative_p12, base$effective_liberal_p12) - c(1e-4,1e-4,1e-5,1e-6,1e-4)) > 1e-12)
        for (h in 0:4) base[[paste0("PP.H",h)]] <- unname(result$summary[[paste0("PP.H",h,".abf")]])
        base$H4_p12_1e_6 <- unname(fits[[1]]$summary[["PP.H4.abf"]])
        base$H4_p12_1e_4 <- unname(fits[[3]]$summary[["PP.H4.abf"]])
        base$H4_over_H3_H4 <- base$PP.H4/(base$PP.H3+base$PP.H4)
        pp <- result$results[,c("snp","SNP.PP.H4")]
        pp <- pp[order(-pp$SNP.PP.H4), ]
        pp$in_shared_cs95 <- c(0, head(cumsum(pp$SNP.PP.H4), -1)) < 0.95
        base$shared_cs95_size <- sum(pp$in_shared_cs95)
        base$top_shared_key <- pp$snp[[1]]
        base$top_shared_rsid <- as.character(merged$rsid[match(pp$snp[[1]],merged$key)])
        base$top_shared_conditional_posterior <- pp$SNP.PP.H4[[1]]
        base$warnings <- gsub("[\r\n\t]+", " ", paste(unique(warnings),collapse=" | "))
        detail <- merge(merged,pp,by.x="key",by.y="snp")
        detail$comparison_id <- id
        write.table(detail, details_connection, sep="\t", quote=FALSE, row.names=FALSE, col.names=detail_header)
        detail_header <- FALSE
        stopifnot(abs(sum(unlist(base[paste0("PP.H",0:4)]))-1) < 1e-8,
                  abs(sum(pp$SNP.PP.H4)-1) < 1e-8)
      }
      tables[[length(tables)+1]] <- base
      for (j in seq_len(nrow(targets))) {
        candidate <- targets[j, ]
        out <- data.frame(comparison_id=id, variant=candidate$variant,
          candidate_key=candidate$variant_key, gene=candidate$gene,
          crispr_status=candidate$crispr_status,
          candidate_in_gwas=candidate$variant_key %in% g$key,
          candidate_in_eqtl=candidate$variant_key %in% eqtl$key,
          candidate_in_shared=candidate$variant_key %in% merged$key,
          candidate_conditional_H4_posterior=NA_real_, candidate_in_shared_cs95=NA,
          candidate_is_top_shared=NA, candidate_gwas_beta_ALT=NA_real_,
          candidate_eqtl_beta_ALT=NA_real_, stringsAsFactors=FALSE)
        if (!is.null(result) && out$candidate_in_shared) {
          k <- match(candidate$variant_key, pp$snp)
          m <- match(candidate$variant_key, merged$key)
          out$candidate_conditional_H4_posterior <- pp$SNP.PP.H4[k]
          out$candidate_in_shared_cs95 <- pp$in_shared_cs95[k]
          out$candidate_is_top_shared <- candidate$variant_key == base$top_shared_key
          out$candidate_gwas_beta_ALT <- merged$beta.gwas[m]
          out$candidate_eqtl_beta_ALT <- merged$beta.eqtl[m]
        }
        candidate_tables[[length(candidate_tables)+1]] <- out
      }
    }
  }
  cat(trait, query$locus, query$tissue, "comparisons", length(tables), "\n")
}
close(details_connection)
summary <- do.call(rbind,tables)
candidates <- do.call(rbind,candidate_tables)
stopifnot(!anyDuplicated(summary$comparison_id))
write.table(summary,file.path(outdir,"coloc_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(candidates,file.path(outdir,"candidate_support.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
roundtrip <- read_tsv(file.path(outdir,"coloc_summary.tsv"))
stopifnot(nrow(roundtrip) == nrow(summary),
          identical(roundtrip$comparison_id,summary$comparison_id),
          all.equal(roundtrip$PP.H4,summary$PP.H4,tolerance=1e-12))
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))
writeLines(format(Sys.time(),tz="UTC",usetz=TRUE),file.path(outdir,"success"))
