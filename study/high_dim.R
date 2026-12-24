source("study/methods.R")
for(r in 1:30) for(i in 14:15){
  p <- sprintf("study/runs/high_%03d_%02d.csv",i,r)
  if(!file.exists(p)) write.csv(trial(design[i,],r,"LRS_sparse"),p,row.names=FALSE)
}
