args <- commandArgs(trailingOnly=TRUE)
x <- read.delim(args[1],check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(nrow(x)==5166,all(is.finite(x$Enrichment_p)))
errors <- c(three_annotations_5166=max(abs(p.adjust(x$Enrichment_p,'BH')-x$q_three_annotations_5166)))
i <- which(x$annotation=='FP10')
stopifnot(length(i)==1722)
errors <- c(errors,FP10_only_1722=max(abs(p.adjust(x$Enrichment_p[i],'BH')-x$q_FP10_only_1722[i])))
i <- which(x$annotation %in% c('FP10','NDRraw'))
stopifnot(length(i)==3444)
errors <- c(errors,FP10_NDR_3444=max(abs(p.adjust(x$Enrichment_p[i],'BH')-x$q_FP10_NDR_3444[i])))
within <- 0
for (trait in unique(x$trait)) {
    i <- which(x$trait==trait)
    stopifnot(length(i)==63)
    within <- max(within,max(abs(p.adjust(x$Enrichment_p[i],'BH')-x$q_within_trait_63[i])))
}
errors <- c(errors,within_trait_63=within)
stopifnot(all(errors<1e-12))
write.table(data.frame(test=names(errors),maximum_error=errors,pass=TRUE),args[2],sep='\t',quote=FALSE,row.names=FALSE)
