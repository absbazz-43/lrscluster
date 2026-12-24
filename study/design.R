# Design IDs and method IDs are part of the seed schedule.
base <- list(n=160L,p=5L,k=3L,d=2L,separation=4,shape="gaussian",warp=0,
             imbalance=0,outlier_frac=0,noise_cor=0,rotate=FALSE)
cases <- list()
add <- function(group,level,...) {
  a <- utils::modifyList(base,list(...))
  id <- length(cases)+1L
  cases[[id]] <<- data.frame(id,group,level=as.character(level),as.data.frame(a),stringsAsFactors=FALSE)
}
for(n in c(50,100,250,500,1000,2500,5000,10000)) add("size",n,n=n)
for(p in c(5,10,25,50,100,200,500)) add("features",p,p=p)
for(p in c(5,10,25,50,100)) add("rotated",p,p=p,rotate=TRUE)
for(k in c(2,3,5,8)) add("groups",k,k=k)
for(a in c(2,3,4,6,8)) add("separation",a,separation=a)
for(a in c(0,.25,.5,1,2)) add("curvature",a,warp=a)
for(a in c("linear","gaussian","anisotropic","bands","moons","rings","spirals","heavy_t","density"))
  add("geometry",a,shape=a,p=2L,k=if(a %in% c("moons","rings","spirals")) 2L else 3L)
for(a in c(2,5,10,20)) add("signal",a,d=a,p=50L)
for(a in c(0,.5,1,1.5)) add("imbalance",a,imbalance=a)
for(a in c(0,.02,.05,.1)) add("outliers",a,outlier_frac=a)
for(a in c(0,.3,.6,.9,.99)) add("correlation",a,noise_cor=a,p=25L)
for(a in c("normal","uniform")) add("null",a,shape=a,k=1L)
design <- do.call(rbind,cases)
generate <- function(s,r) {
  set.seed(810000L+100L*s$id+r)
  n <- s$n+100L
  if(s$group=="null"){
    x <- matrix(if(s$shape=="normal") rnorm(n*s$p) else runif(n*s$p),n)
    y <- rep(1L,n)
  } else if(s$shape %in% c("linear","heavy_t","density")) {
    y <- sample(rep(1:3,length.out=n))
    if(s$shape=="linear") x <- cbind(4*(y-2)+runif(n,-1,1),runif(n,-1,1))
    else {
      theta <- 2*pi*y/3
      x <- 4/sqrt(3)*cbind(cos(theta),sin(theta))+
        if(s$shape=="heavy_t") matrix(rt(n*2,3)/sqrt(3),n) else
          matrix(rnorm(n*2),n)*c(.22,.75,1.65)[y]
    }
  } else {
    args <- as.list(s[names(base)])
    args$n <- n
    d <- do.call(simulate_design,args)
    x <- d$x
    y <- d$truth
  }
  colnames(x) <- paste0("x",seq_len(ncol(x)))
  tr <- seq_len(s$n)
  list(x=x[tr,,drop=FALSE],y=y[tr],test=x[-tr,,drop=FALSE],truth=y[-tr])
}
