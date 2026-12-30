suppressPackageStartupMessages(library(susieR))
stopifnot(as.character(packageVersion("susieR"))=="0.14.2")
fit=readRDS("work/9.su/fit.rds")
x=read.delim("work/9.su/pip.tsv")
j=which(x$rsid=="rs731499")
stopifnot(length(j)==1, ncol(fit$alpha)==nrow(x),max(abs(x$pip-fit$pip))<1e-8)
raw=susie_get_cs(fit,coverage=.95,dedup=FALSE)
uq=susie_get_cs(fit,coverage=.95,dedup=TRUE)
z=data.frame(effect=seq_len(nrow(fit$alpha)),V=fit$V,target_alpha=fit$alpha[,j],size=NA,coverage=NA,member=FALSE,unique_set=FALSE,reported=FALSE)
for (l in seq_along(raw$cs)) {
  k=as.integer(sub("L","",names(raw$cs)[l]))
  idx=raw$cs[[l]]
  z$size[k]=length(idx)
  z$coverage[k]=sum(fit$alpha[k,idx])
  z$member[k]=j %in% idx
  z$unique_set[k]=paste0("L",k) %in% names(uq$cs)
  z$reported[k]=k %in% fit$sets$cs_index
  if (j %in% idx) {
    write.table(data.frame(index=idx,rsid=x$rsid[idx],alpha=fit$alpha[k,idx]),paste0("work/9.su_component2.",k,".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  }
}
print(z)
print(fit$sets$requested_coverage)
print(fit$sets$cs_index)
stopifnot(abs(1-prod(1-z$target_alpha[z$V>1e-9])-x$pip[j])<1e-7)
write.table(z,"receipts/RBC_effects.tsv",sep="\t",row.names=FALSE,quote=FALSE)
