source("load_lrs.R")
source("load_studies.R")
source("study/design.R")
libs <- c("dbscan","cluster","e1071","mclust","kernlab")
missing_libs <- libs[!vapply(libs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_libs)) stop("Install required packages: ",paste(missing_libs,collapse=", "))
suppressPackageStartupMessages(library(mclust))
pool <- suppressMessages(cmp_methods())
primary <- c("LRS","KM1","KM10","KMpp","DB_free","DB_k","HDB_free","HDB_k")
others <- c("ward","hclust_average","hclust_single","hclust_complete","pam","clara","fuzzy_cmeans","bisecting","mclust","spectral","LRS_margin","LRS_sparse","LRS_SVM","LRS_Lloyd","LRS_parallel","LRS_full","LRS_gap")
all_methods <- c(primary,others)
schedule <- function(s) {
  if(s$group=="null") return(c("LRS_gap","DB_free","HDB_free"))
  a <- primary
  if(s$n<=1000) a <- c(a,others[1:8])
  if(s$n<=500 && s$p<=25) a <- c(a,"mclust","spectral")
  if(s$n<=1000 && s$p<=100) a <- c(a,"LRS_margin","LRS_sparse","LRS_SVM","LRS_Lloyd","LRS_full")
  if(s$group=="geometry") a <- c(a,"LRS_parallel","LRS_gap")
  a
}
density_fit <- function(x,k,name){
  h <- startsWith(name,"HDB")
  guided <- endsWith(name,"_k")
  m <- min(10L,max(4L,ncol(x)+1L))
  if(h){
    grid <- if(guided) unique(c(5L,10L,15L)) else 5L
    cand <- lapply(grid,function(b) dbscan::hdbscan(x,minPts=b)$cluster)
  } else {
    kd <- dbscan::kNNdist(x,k=m-1L)
    grid <- as.numeric(quantile(kd,if(guided)c(.5,.7,.8,.9,.95,.99) else .9))
    cand <- lapply(grid,function(e) dbscan::dbscan(x,eps=e,minPts=m)$cluster)
  }
  j <- if(guided) order(abs(vapply(cand,max,numeric(1))-k),vapply(cand,function(z)mean(z==0),numeric(1)))[1] else 1L
  raw <- cand[[j]]
  labels <- raw
  keep <- which(raw>0)
  noise <- which(raw==0)
  if(!length(keep)) labels[] <- 1L
  else if(length(noise)) labels[noise] <- raw[keep[dbscan::kNN(x[keep,,drop=FALSE],k=1,query=x[noise,,drop=FALSE])$id[,1]]]
  list(cluster=labels,raw=raw,tuning=grid[j],predict=function(z)
    if(!length(keep)) rep(1L,nrow(z)) else raw[keep[dbscan::kNN(x[keep,,drop=FALSE],k=1,query=z)$id[,1]]])
}
fit_one <- function(name,x,k) {
  if(name %in% primary[5:8]) return(density_fit(x,k,name))
  if(name %in% c("KM1","KM10","KMpp")){
    f <- if(name=="KMpp") kmeans_plus_plus(x,k,10L) else
      kmeans(x,k,nstart=if(name=="KM1") 1L else 10L,algorithm="Lloyd",iter.max=100L)
    if(!kmeans_ok(f,100L)) stop("K-means failed to converge")
    return(center_wrap(f$cluster,f$centers))
  }
  if(name=="LRS_gap") return(lrs_wrap(select_k(x,6,"gap",B=10,min_size=3)$selected_fit))
  if(name=="LRS_full") return(lrs_wrap(lrs(x,k,min_size=3,svm=TRUE,sparse=TRUE,margin_weight=10)))
  if(name=="LRS_parallel") return(lrs_wrap(lrs_parallel(x,k,margin_weight=10,angle_step=5)))
  pool[[name]]$fit(x,k)
}
seed_fit <- function(s,r,name) set.seed(1000000L+s$id*10000L+r*100L+match(name,all_methods))
trial <- function(s,r,methods=schedule(s)) {
  d <- generate(s,r)
  ii <- if(s$n<=1000) seq_len(s$n) else sample.int(s$n,1000)
  xx <- d$x[ii,,drop=FALSE]
  dd <- dist(xx)
  out <- lapply(methods,function(name) {
    seed_fit(s,r,name)
    warning_text <- ""
    row <- data.frame(id=s$id,rep=r,method=name,k_found=NA,ari=NA,nmi=NA,test_ari=NA,
       silhouette=NA,db_index=NA,seconds=NA,noise=NA,raw_ari=NA,tuning=NA,warning="",error="")
    row <- tryCatch(withCallingHandlers({
      tm <- proc.time()[3]
      f <- fit_one(name,d$x,s$k)
      row$seconds <- unname(proc.time()[3]-tm)
      z <- f$cluster
      stopifnot(length(z)==s$n,!anyNA(z))
      raw <- if(is.null(f$raw)) z else f$raw
      row$noise <- mean(raw==0)
      row$k_found <- length(unique(raw[raw!=0]))
      if(!is.null(f$tuning)) row$tuning <- f$tuning
      if(s$group!="null"){
        row$ari <- adjusted_rand(d$y,z)
        row$raw_ari <- adjusted_rand(d$y,raw)
        row$nmi <- normalized_mutual_info(d$y,z)
        row$test_ari <- adjusted_rand(d$truth,f$predict(d$test))
      }
      sub <- as.integer(factor(z[ii]))
      if(max(sub)>1 && max(sub)<length(ii)){
        row$silhouette <- mean(cluster::silhouette(sub,dd)[,3])
        row$db_index <- davies_bouldin(xx,sub)
      }
      row
    },warning=function(w){warning_text <<- conditionMessage(w);invokeRestart("muffleWarning")}),
    error=function(e){row$error <- conditionMessage(e);row})
    row$warning <- warning_text
    row
  })
  do.call(rbind,out)
}
