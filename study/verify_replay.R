source("study/methods.R")
logs <- read.csv("study/results/fits.csv",na.strings=c("NA",""))
for(i in c(9,35,38,39,40,41,59,61)){
  methods <- intersect(schedule(design[i,]),c(primary,"ward","spectral","LRS_margin","LRS_sparse","LRS_SVM"))
  r <- trial(design[i,],1,methods)
  ref <- subset(logs,id==i & rep==1)
  ref <- ref[match(r$method,ref$method),]
  for(n in c("k_found","ari","test_ari","nmi","noise","raw_ari","silhouette","db_index"))
    stopifnot(isTRUE(all.equal(as.numeric(r[[n]]),as.numeric(ref[[n]]),tolerance=1e-7,check.attributes=FALSE)))
  cat("Replayed",length(methods),"fits in condition",i,"\n")
}
