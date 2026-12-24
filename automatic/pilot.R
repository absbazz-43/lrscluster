source("load_lrs.R")
source("study/design.R")
jobs <- expand.grid(id=c(35:43,61:62,28),r=1:5)
run <- function(j){
 s <- design[jobs$id[j],]
 d <- generate(s,100+jobs$r[j])
 f <- lrs_auto(d$x,B=59,seed=100+j)
 data.frame(j,level=s$level,k=s$k,chosen=f$achieved_k,ari=adjusted_rand(d$y,f$cluster))
}
out <- parallel::mclapply(seq_len(nrow(jobs)),run,mc.cores=if(.Platform$OS.type=="windows") 1L else 7L,mc.set.seed=FALSE)
print(with(do.call(rbind,out),table(level,chosen)))
