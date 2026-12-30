#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
root <- args[[1]]
task_index <- as.integer(args[[2]])
phase <- args[[3]]
stopifnot(phase %in% c("priority","background"))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(coloc))
setDTthreads(1)
read_gz <- function(path) fread(cmd=paste("gzip -dc",shQuote(path)),sep="\t",na.strings=c("NA",""),showProgress=FALSE)
tasks <- fread(file.path(root,"metadata/tasks.tsv"))
task <- tasks[tasks$task_id == task_index, ]
stopifnot(nrow(task)==1)
trait <- task$trait
chromosome_id <- as.character(task$chrom)
out <- file.path(root,"results",phase,paste0(trait,"_chr",chromosome_id))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,"success"))) quit(status=0)
gwas <- read_gz(file.path(root,"gwas",trait,paste0("chr",chromosome_id,".tsv.gz")))
setorder(gwas,pos,key)
stopifnot(!anyDuplicated(gwas$key))
gwas[, row_id := .I]
positions <- gwas$pos
key_index <- gwas[,c("key","row_id"),with=FALSE]
setkeyv(key_index,"key")
candidates <- fread(file.path(root,"metadata/candidates.tsv"),colClasses=c(chrom="character"))
candidates <- candidates[candidates$chrom == chromosome_id, ]
links <- fread(file.path(root,"metadata/linked_genes.tsv"))
annotations <- data.table(variant_key=gwas$key,source_id=gwas$source_id,pos=gwas$pos,
    eqtl_gene_matches=0L,tested_gene_comparisons=0L,best_gene_id="",best_gene="",best_tissue="",
    best_within_comparison_joint_support=0,regional_H4=NA_real_,conservative_H4=NA_real_,
    conditional_shared_posterior=NA_real_)
setnames(annotations,"variant_key","key")
summaries <- list()
candidate_rows <- list()
cs_connection <- gzfile(file.path(out,"shared_sets_H4_ge_0.5.tsv.gz"),"wt")
cs_header <- TRUE

estimate_sd <- function(d) {
    x <- 1/d$se^2
    y <- 2*d$n*d$maf*(1-d$maf)
    scale <- max(x)
    coefficient <- sum((x/scale)*y)/sum((x/scale)^2)/scale
    if(!is.finite(coefficient) || coefficient<=0) stop("Invalid phenotype SD estimate")
    sqrt(coefficient)
}

for(tissue in c("Whole_Blood","Spleen")) {
    tissue_root <- file.path(root,"eqtl",tissue,paste0("chr",chromosome_id))
    if(!file.exists(file.path(tissue_root,"success"))) {
        # Only permit a genuinely absent GTEx chromosome, not failed preparation.
        eqtl_tasks <- fread(file.path(root,"metadata/eqtl_tasks.tsv"),colClasses=c(chrom="character"))
        if(any(eqtl_tasks$tissue==tissue & eqtl_tasks$chrom==chromosome_id)) stop("Incomplete eQTL preparation")
        next
    }
    genes <- fread(file.path(tissue_root,"genes.tsv"))
    genes <- genes[genes$priority == as.integer(phase=="priority"), ]
    for(i in seq_len(nrow(genes))) {
        gene <- genes[i, ]
        eqtl_all <- read_gz(file.path(tissue_root,"genes",paste0(gene$gene_id,".tsv.gz")))
        stopifnot(!anyDuplicated(eqtl_all$key))
        linked_keys <- links$variant_key[links$gene_id==gene$gene_id]
        related <- candidates[(candidates$pos>=gene$region_start & candidates$pos<=gene$region_end) |
                               candidates$variant_key %in% linked_keys, ]
        for(window in c("full_cis","tss_500kb")) {
            start <- gene$region_start
            end <- gene$region_end
            if(window=="tss_500kb") {
                start <- max(start,gene$center-500000)
                end <- min(end,gene$center+500000)
            }
            eqtl <- eqtl_all[eqtl_all$pos>=start & eqtl_all$pos<=end, ]
            first <- findInterval(start-1,positions)+1L
            last <- findInterval(end,positions)
            region <- if(first<=last) gwas[first:last, ] else gwas[0, ]
            ids <- key_index[.(eqtl$key),row_id]
            hit <- which(!is.na(ids))
            eq <- eqtl[hit, ]
            gw <- gwas[ids[hit], ]
            stopifnot(identical(gw$key,eq$key))
            if(window=="full_cis" && length(hit)) {
                annotations[ids[hit],eqtl_gene_matches:=eqtl_gene_matches+1L]
            }
            comparison <- paste(trait,chromosome_id,tissue,gene$gene_id,window,sep="__")
            base <- data.table(comparison_id=comparison,trait=trait,chrom=chromosome_id,tissue=tissue,
                gene_id=gene$gene_id,gene=gene$gene,phase=phase,window=window,
                region_start=start,region_end=end,center_source=gene$center_source,
                n_gwas=nrow(region),n_eqtl=nrow(eqtl),n_common=nrow(eq),
                eqtl_coverage=if(nrow(eqtl)) nrow(eq)/nrow(eqtl) else NA_real_,
                gwas_sdY=NA_real_,eqtl_sdY=NA_real_,gwas_n_min=NA_real_,gwas_n_max=NA_real_,
                PP.H0=NA_real_,PP.H1=NA_real_,PP.H2=NA_real_,PP.H3=NA_real_,PP.H4=NA_real_,
                H4_conservative=NA_real_,H4_liberal=NA_real_,effective_p1=NA_real_,effective_p2=NA_real_,
                effective_p12=NA_real_,effective_conservative_p12=NA_real_,effective_liberal_p12=NA_real_,
                top_shared_key="",top_shared_rsid="",top_shared_conditional_posterior=NA_real_,
                min_gwas_p=NA_real_,min_eqtl_p=NA_real_,shared_cs95_size=NA_integer_,
                status=if(nrow(eq)>=50) "tested" else "insufficient_shared_variants",warnings="")
            pp <- numeric()
            names(pp) <- character()
            cskeys <- character()
            if(base$status=="tested") {
                base$gwas_sdY <- estimate_sd(region)
                base$eqtl_sdY <- estimate_sd(eqtl)
                base$gwas_n_min <- min(region$n)
                base$gwas_n_max <- max(region$n)
                base$min_gwas_p <- min(2*pnorm(-abs(gw$beta/gw$se)))
                base$min_eqtl_p <- min(2*pnorm(-abs(eq$beta/eq$se)))
                d1 <- list(beta=gw$beta,varbeta=gw$se^2,snp=gw$key,type="quant",sdY=base$gwas_sdY,N=median(gw$n))
                d2 <- list(beta=eq$beta,varbeta=eq$se^2,snp=eq$key,type="quant",sdY=base$eqtl_sdY,N=median(eq$n))
                warnings <- character()
                fits <- lapply(c(1e-6,1e-5,1e-4),function(prior) {
                    fit <- NULL
                    invisible(capture.output(fit <- withCallingHandlers(
                        coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=prior),
                        warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})))
                    fit
                })
                fit <- fits[[2]]
                for(h in 0:4) base[[paste0("PP.H",h)]] <- unname(fit$summary[[paste0("PP.H",h,".abf")]])
                base$H4_conservative <- unname(fits[[1]]$summary[["PP.H4.abf"]])
                base$H4_liberal <- unname(fits[[3]]$summary[["PP.H4.abf"]])
                base$effective_p1 <- unname(fit$priors[["p1"]])
                base$effective_p2 <- unname(fit$priors[["p2"]])
                base$effective_p12 <- unname(fit$priors[["p12"]])
                base$effective_conservative_p12 <- unname(fits[[1]]$priors[["p12"]])
                base$effective_liberal_p12 <- unname(fits[[3]]$priors[["p12"]])
                base$warnings <- gsub("[\r\n\t]+"," ",paste(unique(warnings),collapse=" | "))
                pp <- setNames(fit$results$SNP.PP.H4,fit$results$snp)
                order_pp <- order(-pp)
                cumulative_before <- c(0,head(cumsum(pp[order_pp]),-1))
                cskeys <- names(pp)[order_pp[cumulative_before<.95]]
                top <- names(pp)[which.max(pp)]
                base$top_shared_key <- top
                base$top_shared_rsid <- as.character(eq$rsid[match(top,eq$key)])
                base$top_shared_conditional_posterior <- max(pp)
                base$shared_cs95_size <- length(cskeys)
                stopifnot(abs(sum(pp)-1)<1e-8,abs(sum(unlist(base[,paste0("PP.H",0:4),with=FALSE]))-1)<1e-8)
                if(base$PP.H4>=.5) {
                    detail <- data.frame(comparison_id=comparison,key=cskeys,conditional_H4_posterior=unname(pp[cskeys]))
                    write.table(detail,cs_connection,sep="\t",quote=FALSE,row.names=FALSE,col.names=cs_header)
                    cs_header <- FALSE
                }
                if(window=="full_cis") {
                    ids_fit <- key_index[.(names(pp)),row_id]
                    annotations[ids_fit,tested_gene_comparisons:=tested_gene_comparisons+1L]
                    joint <- unname(pp)*base$PP.H4
                    improve <- which(joint>annotations$best_within_comparison_joint_support[ids_fit])
                    if(length(improve)) {
                        idx <- ids_fit[improve]
                        annotations[idx,`:=`(best_gene_id=gene$gene_id,best_gene=gene$gene,best_tissue=tissue,
                            best_within_comparison_joint_support=joint[improve],regional_H4=base$PP.H4,
                            conservative_H4=base$H4_conservative,conditional_shared_posterior=unname(pp)[improve])]
                    }
                }
            }
            summaries[[length(summaries)+1L]] <- base
            if(nrow(related)) {
                for(j in seq_len(nrow(related))) {
                    v <- related[j, ]
                    k <- if("match_key" %in% names(v)) v$match_key else v$variant_key
                    candidate_position <- if("match_pos" %in% names(v) && !is.na(v$match_pos)) v$match_pos else v$pos
                    candidate_rows[[length(candidate_rows)+1L]] <- data.table(
                        comparison_id=comparison,variant_key=v$variant_key,match_key=k,gwfm_ids=v$gwfm_ids,foodie_id=v$foodie_id,
                        linked_gene=v$variant_key %in% linked_keys,candidate_in_window=candidate_position>=start & candidate_position<=end,
                        candidate_in_gwas=k %in% region$key,candidate_in_eqtl=k %in% eqtl$key,
                        candidate_in_shared=k %in% eq$key,conditional_H4_posterior=if(k %in% names(pp)) unname(pp[k]) else NA_real_,
                        candidate_is_top=if(length(pp)) k==base$top_shared_key else NA,
                        in_shared_cs95=if(length(pp)) k %in% cskeys else NA)
                }
            }
        }
        if(i %% 25L==0L) cat(trait,chromosome_id,tissue,phase,i,"/",nrow(genes),"genes\n")
    }
}
close(cs_connection)
summary <- if(length(summaries)) rbindlist(summaries,fill=TRUE) else data.table(comparison_id=character(),status=character())
candidate <- if(length(candidate_rows)) rbindlist(candidate_rows,fill=TRUE) else data.table(comparison_id=character(),variant_key=character())
stopifnot(!anyDuplicated(summary$comparison_id))
fwrite(summary,file.path(out,"summary.tsv"),sep="\t",quote=TRUE,na="NA")
fwrite(candidate,file.path(out,"foodie_candidates.tsv.gz"),sep="\t",quote=TRUE,na="NA",compress="gzip")
annotations[,coverage_status:=fifelse(tested_gene_comparisons>0,"tested_in_cis_coloc",
    fifelse(eqtl_gene_matches>0,"eqtl_match_but_insufficient_shared_variants","no_matching_eqtl_in_this_phase"))]
fwrite(annotations,file.path(out,"variant_coverage.tsv.gz"),sep="\t",quote=TRUE,na="NA",compress="gzip")
stopifnot(nrow(fread(file.path(out,"summary.tsv")))==nrow(summary))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(format(Sys.time(),tz="UTC",usetz=TRUE),file.path(out,"success"))
