# Start in the extracted project folder. No downloads or setup required.
source("load_lrs.R")
set.seed(245)
bands <- simulate_design(n=200,p=2,k=3,shape="bands")
x <- bands$x
# Only x enters selection. Labels appear below solely for evaluation.
fit <- lrs(x,k="auto",seed=42)
print(fit)
print(fit$selection_table,digits=4,row.names=FALSE)
cat("Agreement with simulation labels:",adjusted_rand(bands$truth,fit$cluster),"\n")
stopifnot(identical(predict(fit,x),fit$cluster))
dir.create("results",showWarnings=FALSE)
write.csv(fit$selection_table,"results/auto_decisions.csv",row.names=FALSE)
write.csv(data.frame(x,group=fit$cluster),"results/auto_groups.csv",row.names=FALSE)
saveRDS(fit,"results/auto_fit.rds")
local({
  pdf("results/auto_bands.pdf",width=8,height=6)
  on.exit(dev.off())
  plot(fit,x,main=paste("LRS selected",fit$achieved_k,"groups"))
})
