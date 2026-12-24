source("study/methods.R")
dir.create("study/checks",showWarnings=FALSE)
# Paired sensitivity analysis. Reuse geometry 38 and rotate it before any scaling.
methods_band <- c("LRS","LRS_margin","KMpp","DB_free","HDB_free")
for(r in 1:30){
  path <- sprintf("study/checks/b%02d.csv",r)
  if(file.exists(path)) next
  d <- generate(design[38,],r)
  rows <- list()
  for(angle in c(0,30,45)) for(std in c(FALSE,TRUE)) {
    t <- angle*pi/180
    A <- matrix(c(cos(t),sin(t),-sin(t),cos(t)),2)
    x <- d$x %*% A
    tx <- d$test %*% A
    if(std){
      x <- scale(x)
      tx <- scale(tx,center=attr(x,"scaled:center"),scale=attr(x,"scaled:scale"))
    }
    for(name in methods_band){
      seed_fit(design[38,],r,name)
      fit <- fit_one(name,x,3L)
      rows[[length(rows)+1L]] <- data.frame(rep=r,angle=angle,standardized=std,method=name,
          train_ARI=adjusted_rand(d$y,fit$cluster),test_ARI=adjusted_rand(d$truth,fit$predict(tx)))
    }
  }
  write.csv(do.call(rbind,rows),path,row.names=FALSE)
}
