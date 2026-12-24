source("study/methods.R")
dir.create("study/runs",showWarnings=FALSE)
workers <- as.integer(Sys.getenv("LRS_WORKERS","1"))
ids <- as.integer(strsplit(Sys.getenv("LRS_IDS",paste(design$id,collapse=",")),",")[[1]])
reps <- as.integer(Sys.getenv("LRS_REPS","30"))
jobs <- expand.grid(id=ids,r=seq_len(reps))
run_job <- function(i){
  s <- design[jobs$id[i],]
  r <- jobs$r[i]
  path <- sprintf("study/runs/%03d_%02d.csv",s$id,r)
  if(file.exists(path)) return(TRUE)
  a <- trial(s,r)
  write.csv(a,paste0(path,".tmp"),row.names=FALSE)
  file.rename(paste0(path,".tmp"),path)
}
if(.Platform$OS.type=="windows") workers <- 1L
for(big in c(FALSE,TRUE)){
  idx <- which((design$n[jobs$id]>2500)==big)
  if(!length(idx)) next
  done <- parallel::mclapply(idx,run_job,mc.cores=if(big) min(workers,2L) else workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(done,isTRUE,logical(1))))
}
