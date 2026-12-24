# From lrsclust.Rproj. Install e1071 once if needed. Original results stay intact.
source("load_lrs.R")
source("study/design.R")
source("inst/benchmarks/compare_all.R")
stopifnot(requireNamespace("e1071",quietly=TRUE))
# Preserve the numeric method positions from study/methods.R
index <- c(LRS_margin=19L,LRS_SVM=21L,LRS_Lloyd=22L,LRS_full=24L)
# Check the original method order directly.
expr <- parse("study/methods.R")
for(e in expr) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&
  as.character(e[[2]])[1] %in% c("primary","others","all_methods")) eval(e)
stopifnot(all(all_methods[index]==names(index)))
one <- function(job) {
  i <- job$id; r <- job$rep; method <- job$method
  s <- design[i,]; d <- generate(s,r)
  seed <- 1000000L+i*10000L+r*100L+index[[method]]
  set.seed(seed)
  f <- lrs(d$x,k=3,min_size=3,svm=method %in% c("LRS_SVM","LRS_full"),
           sparse=method=="LRS_full",margin_weight=if(method %in% c("LRS_margin","LRS_full")) 10 else 0)
  km <- if(method=="LRS_Lloyd") refine_with_kmeans(f,d$x) else NULL
  pred <- if(is.null(km)) predict(f,d$test) else nearest_center(d$test,km$centers)
  data.frame(id=i,p=s$p,rep=r,method=method,seed=seed,
             fallback=method=="LRS_Lloyd"&&is.null(km),test_ari=adjusted_rand(d$truth,pred))
}
arch <- read.csv("study/results/fits.csv")
for(m in names(index)){
  a <- one(data.frame(id=13L,rep=1L,method=m))
  expected <- subset(arch,id==13 & rep==1 & method==m)$test_ari
  stopifnot(length(expected)==1,abs(a$test_ari-expected)<1e-9)
}
jobs <- expand.grid(id=14:15,rep=1:30,method=names(index),stringsAsFactors=FALSE)
cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("LRS_WORKERS","1"))
v <- parallel::mclapply(seq_len(nrow(jobs)),function(i) one(jobs[i,]),mc.cores=cores,mc.set.seed=FALSE)
stopifnot(all(vapply(v,is.data.frame,logical(1))))
v <- do.call(rbind,v)
stopifnot(nrow(v)==240,all(is.finite(v$test_ari)),all(table(v$id,v$method)==30))
write.csv(v,"Paper1/revised/additional_fits.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"Paper1/revised/session.txt")
print(aggregate(test_ari~p+method,v,mean))
