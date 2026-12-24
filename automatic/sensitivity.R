source("load_lrs.R")
source("study/design.R")
# The same 100 independent uniform clouds as the validation grid.
test_box <- function(r) {
  s <- design[62,]
  s$id <- 1140L
  d <- generate(s,r)
  fit <- lrs_auto(d$x,seed=1790000L+r,B=99,k_max=6,null="uniform")
  data.frame(rep=r,true_k=1,k_hat=fit$achieved_k,
             draws=fit$selection_table$draws[1])
}
workers <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("LRS_WORKERS","1"))
box <- do.call(rbind,parallel::mclapply(1:100,test_box,mc.cores=workers,mc.set.seed=FALSE))
write.csv(box,"automatic/uniform_reference.csv",row.names=FALSE)
# Sensitivity to the margin parameter with the default reference budget.
rows <- list()
for(dataset in c("iris","bands")){
  if(dataset=="iris"){
    x <- iris[,1:4]
    truth <- iris$Species
  } else {
    set.seed(245)
    d <- simulate_design(n=200,p=2,k=3,shape="bands")
    x <- d$x
    truth <- d$truth
  }
  for(weight in c(0,2,5,10)){
    f <- lrs_auto(x,margin_weight=weight,seed=42,standardize=dataset=="iris")
    rows[[length(rows)+1L]] <- data.frame(dataset,weight,k=f$achieved_k,
      ARI=adjusted_rand(truth,f$cluster),root_low=f$selection_table$p_low[1],
      root_high=f$selection_table$p_high[1])
  }
}
write.csv(do.call(rbind,rows),"automatic/weight_sensitivity.csv",row.names=FALSE)
