# Run at project root. No non-base packages required.
source("load_lrs.R")
source("study/design.R")
folder <- "automatic/checkpoints"
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
cases_auto <- c("linear","gaussian","anisotropic","bands","moons","rings","spirals",
                "heavy_t","density","G2","G3","G4","normal","uniform","correlated","wide")
nr <- c(rep(30L,12),100L,100L,100L,10L)
jobs <- do.call(rbind,lapply(seq_along(nr),function(i) data.frame(i=i,r=seq_len(nr[i]))))
set.seed(291)
jobs <- jobs[sample.int(nrow(jobs)),]
one <- function(j){
  i <- jobs$i[j]
  r <- jobs$r[j]
  file <- file.path(folder,sprintf("%02d_%03d.csv",i,r))
  if(file.exists(file)) return(TRUE)
  label <- cases_auto[i]
  s <- design[if(i<=9)34+i else 9,]
  s$id <- 1000L+10L*i
  if(i %in% 10:12) {s$k <- i-8L; s$separation <- 6}
  if(i %in% 13:15) { s$group <- "null"; s$shape <- label; s$k <- 1L }
  if(i==16) {s$n <- 60L;s$p <- 80L;s$k <- 2L;s$separation <- 8}
  if(label=="correlated") s$shape <- "normal"
  d <- generate(s,r)
  if(label=="correlated"){
    transform_x <- function(x) sqrt(.8)*rnorm(nrow(x))+sqrt(.2)*x
    d$x <- transform_x(d$x)
    d$test <- transform_x(d$test)
  }
  seed <- 1776000L+1000L*i+r
  m <- min(s$n,max(5L,ceiling(.03*s$n)))
  methods <- c("rotation","gap","silhouette")
  if(i %in% c(1,4,11,13:15) && r<=20) methods <- c(methods,"bootstrap")
  out <- lapply(methods,function(method){
    auto <- method %in% c("rotation","bootstrap")
    start <- proc.time()[3]
    sel <- if(auto) {
      select_k(d$x,k_max=6,criterion="auto",null=method,B=99L,seed=seed)
    } else {
      select_k(d$x,k_max=6,criterion=method,B=10L,seed=seed,min_size=m,
               margin_weight=10,search=if(s$p==2)"grid" else "projection",angle_step=5)
    }
    seconds <- unname(proc.time()[3]-start)
    f <- sel$selected_fit
    stopifnot(identical(f$cluster,predict(f,d$x)),identical(f$cluster,sel$cluster))
    data.frame(scenario=label,rep=r,method=method,n=s$n,p=s$p,true_k=s$k,
       k_hat=sel$k,correct=sel$k==s$k,under=sel$k<s$k,over=sel$k>s$k,
       test_ARI=if(s$k==1L) NA_real_ else adjusted_rand(d$truth,predict(f,d$test)),
       cap=if(auto)f$cap_reached else sel$k==6,seconds=seconds,
       data_seed=810000L+100L*s$id+r,fit_seed=seed)
  })
  write.csv(do.call(rbind,out),paste0(file,".tmp"),row.names=FALSE)
  file.rename(paste0(file,".tmp"),file)
}
workers <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("LRS_WORKERS","1"))
ok <- parallel::mclapply(seq_len(nrow(jobs)),one,mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(ok,isTRUE,logical(1))))
runs <- do.call(rbind,lapply(list.files(folder,"[.]csv$",full.names=TRUE),read.csv))
stopifnot(nrow(runs)==2130L,!anyDuplicated(runs[,1:3]))
write.csv(runs,"automatic/replicates.csv",row.names=FALSE)
source("automatic/summary.R")
