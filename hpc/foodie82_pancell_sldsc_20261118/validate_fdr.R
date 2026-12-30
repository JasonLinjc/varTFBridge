args <- commandArgs(trailingOnly=TRUE)
x <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE)
stopifnot(nrow(x)==3444, length(unique(x$trait))==82)
stopifnot(all(is.finite(x$Enrichment_p)), all(x$Enrichment_p>=0 & x$Enrichment_p<=1))
q <- p.adjust(x$Enrichment_p, method='BH')
global_error <- max(abs(q-x$enrichment_q_global_3444))
within_error <- 0
for (trait in unique(x$trait)) {
    i <- which(x$trait==trait)
    stopifnot(length(i)==42)
    within_error <- max(within_error, max(abs(p.adjust(x$Enrichment_p[i],method='BH')-x$enrichment_q_within_trait_42[i])))
}
stopifnot(global_error < 1e-12, within_error < 1e-12)
write.table(data.frame(test=c('global_BH_3444','within_trait_BH_42'),
                       max_absolute_difference=c(global_error,within_error),
                       pass=TRUE),file=args[2],sep='\t',quote=FALSE,row.names=FALSE)
