# Recover component weights from the original fits without refitting.
cases <- read.delim("cases.tsv")
summary_rows <- list()
member_rows <- list()
for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    src <- x$source
    variants <- read.delim(file.path(src, "summary.tsv"))
    target <- match(x$rsid, variants$rsid)
    fp <- variants$rsid[variants$position > x$fp_start0 & variants$position <= x$fp_end0]
    fit <- readRDS(file.path(src, "susie/fit.rds"))
    susie <- read.delim(file.path(src, "susie/pip.tsv"))
    stopifnot(identical(variants$rsid, susie$rsid), isTRUE(fit$converged))
    fm <- read.table(file.path(src, "finemap/output.snp"), header=TRUE)
    save_group <- function(method, setting, model_pr, scores, ids, weights) {
        ord <- order(weights, decreasing=TRUE)
        ids <- ids[ord]
        weights <- weights[ord]
        stopifnot(all(ids %in% names(scores)), x$rsid %in% ids, !anyNA(weights))
        summary_rows[[length(summary_rows) + 1]] <<- data.frame(
            trait=x$trait, target=x$rsid, method=method, setting=setting,
            model_probability=model_pr, target_score=unname(scores[x$rsid]),
            cs_size=length(ids), lead=ids[1], target_local_rank=match(x$rsid, ids),
            target_weight=weights[match(x$rsid, ids)], fp_member_weight=sum(weights[ids %in% fp]))
        member_rows[[length(member_rows) + 1]] <<- data.frame(
            trait=x$trait, target=x$rsid, method=method, setting=setting,
            rsid=ids, rank=seq_along(ids), in_fp=ids %in% fp, weight=weights,
            score=unname(scores[ids]))
    }
    for (name in names(fit$sets$cs)) {
        ix <- fit$sets$cs[[name]]
        if (target %in% ix) {
            effect <- as.integer(sub("^L", "", name))
            save_group("SuSiE", name, NA_real_, setNames(susie$pip, susie$rsid),
                       variants$rsid[ix], fit$alpha[effect, ix])
        }
    }
    for (f in Sys.glob(file.path(src, "finemap/output.cred*"))) {
        model_pr <- as.numeric(sub(".*= ", "", readLines(f, n=1)))
        tab <- read.table(f, header=TRUE)
        for (col in grep("^cred", names(tab), value=TRUE)) {
            keep <- !is.na(tab[[col]])
            if (x$rsid %in% tab[[col]]) {
                setting <- paste(basename(f), col, sep="/")
                save_group("FINEMAP", setting, model_pr, setNames(fm$prob, fm$rsid),
                           tab[[col]][keep], tab[[sub("^cred", "prob", col)]][keep])
            }
        }
    }
}
write.table(do.call(rbind, summary_rows), "baseline.tsv", sep="\t", quote=FALSE, row.names=FALSE)
write.table(do.call(rbind, member_rows), "baseline_members.tsv", sep="\t", quote=FALSE, row.names=FALSE)
