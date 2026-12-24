source("load_lrs.R")
source("study/design.R")
local({
 d <- generate(design[38,],1)
 pdf(NULL)
 on.exit(dev.off())
 for(w in c(0,10)){
   f <- lrs(d$x,3,min_size=3,margin_weight=w,seed=42)
   polys <- plot_boundary(f,d$x)
   print(adjusted_rand(d$truth,predict(f,d$test)))
   for(i in 1:3) write.csv(polys[[i]],paste0("Paper1/revised/poly",w,"_",i,".csv"),row.names=FALSE)
   write.csv(data.frame(d$x,g=f$cluster),paste0("Paper1/revised/dots",w,".csv"),row.names=FALSE)
 }
})
