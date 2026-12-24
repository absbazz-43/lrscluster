# Run from the project root. Uses existing results without refitting.
source("load_lrs.R")
local({
  d <- read.csv("study/results/by_condition.csv")
  methods <- c("LRS","KMpp","DB_free","HDB_free")
  labels <- c("LRS","K-means++","DBSCAN","HDBSCAN")
  pdf("study/visual_comparison.pdf",width=10,height=6.5)
  on.exit(dev.off())
  for(g in c("geometry","size","features")){
    m <- d[d$group==g & d$method %in% methods,]
    a <- m[m$method=="LRS",]
    old <- .style()
    par(mar=c(5.5,4.5,5.1,1.6))
    pos <- seq_len(nrow(a))
    plot(NA,xlim=range(pos)+c(-.4,.4),ylim=c(min(-.05,m$test_ARI),1.02),
         xaxt="n",xlab="",ylab="Mean held-out adjusted Rand index")
    .heading(switch(g,geometry="Cluster geometry",size="Training sample size",features="Number of predictors"),
      "LRS and K-means++ receive the true K. DBSCAN and HDBSCAN use the study's unguided settings.")
    .key(labels,.pal(4))
    grid(nx=NA,ny=NULL,col="#DEE8EF",lty=1)
    axis(1,pos,if(g=="geometry") c("Linear","Gaussian","Elongated","Bands","Moons","Rings","Spirals","Heavy tails","Density") else a$level,cex.axis=.8)
    for(j in 1:4){
      b <- m[m$method==methods[j],]
      b <- b[match(a$id,b$id),]
      stopifnot(all(is.finite(b$test_ARI)))
      at <- pos+(j-2.5)*.105
      if(g!="geometry") lines(at,b$test_ARI,col=.pal(4)[j],lwd=1.6)
      segments(at,b$test_ARI-b$test_MCSE,at,b$test_ARI+b$test_MCSE,col=.pal(4)[j],lwd=2)
      points(at,b$test_ARI,col=.pal(4)[j],pch=c(16,17,15,18)[j],cex=1.25)
    }
    mtext("Vertical bars show +/- one Monte Carlo standard error. Positions are evenly spaced by condition.",1,line=2.95,cex=.85)
    mtext("Source: study/results/by_condition.csv. These comparisons use the original fixed-K LRS benchmark.",1,line=4.05,cex=.8)
    par(old)
  }
})
