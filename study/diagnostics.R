source("study/methods.R")
dir.create("study/checks",showWarnings=FALSE)
# Agreement on the rows shared between the full and reduced samples.
stability <- function(s,r){
  d <- generate(s,r)
  set.seed(450000L+100*s$id+r)
  rows <- sort(sample.int(s$n,floor(.8*s$n)))
  use <- if(s$group=="geometry") setdiff(schedule(s),"LRS_gap") else intersect(primary,schedule(s))
  if(s$group=="null") use <- schedule(s)
  do.call(rbind,lapply(use,function(name){
    seed_fit(s,r,name)
    out <- data.frame(id=s$id,rep=r,method=name,agreement=NA,nontrivial=NA,error="")
    tryCatch({
      a <- fit_one(name,d$x,s$k)$cluster[rows]
      set.seed(700000L+10000*s$id+100*r+match(name,all_methods))
      b <- fit_one(name,d$x[rows,,drop=FALSE],s$k)$cluster
      out$agreement <- adjusted_rand(a,b)
      out$nontrivial <- length(unique(a))>1 && length(unique(b))>1
      out
    },error=function(e){out$error <- conditionMessage(e);out})
  }))
}
run_stability <- function(){
  jobs <- expand.grid(id=c(9,13,35:43,61,62),r=10:1)
  for(i in seq_len(nrow(jobs))){
    p <- sprintf("study/checks/s%02d_%02d.csv",jobs$id[i],jobs$r[i])
    if(!file.exists(p)) write.csv(stability(design[jobs$id[i],],jobs$r[i]),p,row.names=FALSE)
  }
}
rss <- function(field) {
  if(!file.exists("/proc/self/status")) return(NA_real_)
  line <- grep(paste0("^",field,":"),readLines("/proc/self/status"),value=TRUE)
  as.numeric(strsplit(line,"[[:space:]]+")[[1]][2])/1024
}
measure <- function(s,name) {
  d <- generate(s,1)
  seed_fit(s,1,name)
  g <- gc(reset=TRUE)
  before <- rss("VmRSS")
  t <- proc.time()[3]
  f <- fit_one(name,d$x,s$k)
  duration <- unname(proc.time()[3]-t)
  high <- rss("VmHWM")
  peak <- gc()
  data.frame(id=s$id,method=name,rep=1,seconds=duration,baseline_MiB=before,
             peak_RSS_MiB=high,R_heap_growth_MiB=sum(peak[,6]-g[,2]),k=length(unique(f$cluster)))
}
run_memory <- function(ids=c(9,13,15,5,6,7,8)){
  for(id in ids){
    s <- design[id,]
    for(name in primary){
      file <- paste0("study/checks/m",id,"_",name,".csv")
      if(file.exists(file)) next
      z <- if(.Platform$OS.type=="windows") measure(s,name) else
        parallel::mccollect(parallel::mcparallel(measure(s,name),mc.set.seed=FALSE))[[1]]
      stopifnot(is.data.frame(z))
      write.csv(z,file,row.names=FALSE)
    }
  }
}
