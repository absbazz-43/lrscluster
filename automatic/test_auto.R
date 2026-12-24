source("load_lrs.R")
local({
  set.seed(6)
  err <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
  x <- matrix(c(1:15,101:115,201:215),ncol=1)
  rng <- .Random.seed
  a <- lrs(x,"auto",seed=801,B=99)
  stopifnot(identical(rng,.Random.seed),a$achieved_k==3,
            identical(a$cluster,predict(a,x)),identical(a$cluster,partition_at_k(a,x,3)),
            all(a$selection_table$status[a$split_history$parent]=="split"))
  b <- select_k(x,criterion="auto",seed=801,B=99)
  c1 <- lrs_report(x,k="auto",seed=801,B=99,verbose=FALSE)
  stopifnot(identical(a,b$selected_fit),identical(a,c1$fit))
  cap <- lrs_auto(x,seed=801,B=99,k_max=2)
  stopifnot(cap$cap_reached,cap$achieved_k==2)
  stopifnot(lrs_auto(x,k_max=1)$achieved_k==1,
            lrs_auto(matrix(2,8,2))$achieved_k==1,
            lrs_auto(matrix(1,1,2),standardize=TRUE)$achieved_k==1)
  stopifnot(err(lrs_auto(x,alpha=1)),err(lrs_auto(x,min_size=0)),
            err(lrs_auto(x,B=0)),err(lrs_auto(x,shrinkage=2)),
            err(lrs_auto(x,alpha=0,seed=801)),err(lrs_auto(x,unused=1)),
            err(lrs(x,"auto",method="parallel")))
  cat("PASS  Public interfaces, cap, prediction, tiny samples and invalid inputs\n")
  for(p in c(1,4,35)){
    z <- matrix(rnorm(20*p),20)
    z[,1] <- z[,1]*1.3
    if(p>1) z[,2] <- z[,1]
    ref <- reference_sampler(z,"rotation",.1)()
    stopifnot(max(abs(colMeans(ref)))<1e-8,
              max(abs(crossprod(scale(z,scale=FALSE))-crossprod(ref)))<1e-7)
    u <- reference_sampler(z,"uniform",.1)()
    stopifnot(isTRUE(all.equal(apply(u,2,range),apply(z,2,range),tolerance=1e-12)))
  }
  cat("PASS  Covariance preservation, singular and wide inputs, bounded reference\n")
  xx <- data.frame(a=rnorm(65),b=rnorm(65),c=rnorm(65))
  for(null in c("rotation","bootstrap","uniform")){
    fit <- function(early) lrs_auto(xx,seed=25,B=39,null=null,standardize=TRUE,
                        early_stop=early,k_max=3,sparse=TRUE,n_random=2)
    f <- fit(TRUE)
    g <- fit(FALSE)
    u <- f$selection_table
    v <- g$selection_table
    good <- v$draws>0
    stopifnot(identical(f$cluster,g$cluster),identical(f$cluster,predict(f,xx[3:1])),
              all(v$p_value[good]==(1+v$exceed[good])/(1+v$planned[good])),
              all(v$p_value[good]>=u$p_low[good]),all(v$p_value[good]<=u$p_high[good]))
  }
  h <- lrs_auto(xx,B=19,alpha=.05,k_max=2,directions="axes",seed=8,margin_weight=0)
  stopifnot(is.finite(h$selection_table$score[1]))
  if(requireNamespace("e1071",quietly=TRUE)){
    sv <- lrs_auto(xx,B=19,k_max=2,seed=47,svm=TRUE,sparse=TRUE)
    stopifnot(identical(sv$cluster,predict(sv,xx)))
    cat("PASS  SVM and sparse options\n")
  }
  cat("PASS  Full-budget and early decisions, seeds, scaling and reference models\n")
})
