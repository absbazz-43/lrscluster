source("study/methods.R")
stopifnot(requireNamespace("sparcl",quietly=TRUE))
# Fixed L1 budget to keep tuning independent of labels.
all_methods <- c(all_methods,"SparseKM")
old_fit <- fit_one
fit_one <- function(name,x,k){
  if(name!="SparseKM") return(old_fit(name,x,k))
  a <- sparcl::KMeansSparseCluster(x,K=k,wbounds=2,nstart=10,silent=TRUE)[[1L]]
  cl <- as.integer(a$Cs)
  centres <- means_of(x,cl)
  list(cluster=cl,predict=function(z){
    d <- vapply(seq_len(k),function(j)drop(sweep(z,2,centres[j,])^2 %*% a$ws),numeric(nrow(z)))
    max.col(-d,ties.method="first")
  })
}
for(r in 1:30) for(i in c(9:20,44:47)){
  p <- sprintf("study/runs/sparse_%03d_%02d.csv",i,r)
  if(!file.exists(p)){
    a <- trial(design[i,],r,"SparseKM")
    write.csv(a,p,row.names=FALSE)
  }
}
