z <- read.csv("automatic/replicates.csv")
stopifnot(nrow(z)==2130L,!anyDuplicated(z[c("scenario","rep","method")]),
          all(z$k_hat %in% 1:6),all(z$correct==(z$k_hat==z$true_k)),
          all(is.finite(z$test_ARI[z$true_k>1])))
# Wilson interval for the binomial probability within one fixed scenario.
summ <- function(x) {
  n <- nrow(x)
  p <- mean(x$correct)
  h <- qnorm(.975)
  center <- (p+h*h/(2*n))/(1+h*h/n)
  half <- h*sqrt(p*(1-p)/n+h*h/(4*n*n))/(1+h*h/n)
  data.frame(scenario=x$scenario[1],method=x$method[1],n=x$n[1],p=x$p[1],
    true_k=x$true_k[1],reps=n,exact=sum(x$correct),recovery=p,
    lower=max(0,center-half),upper=min(1,center+half),under=mean(x$under),
    over=mean(x$over),mean_k=mean(x$k_hat),test_ARI=mean(x$test_ARI),
    median_seconds=median(x$seconds),cap_rate=mean(x$cap))
}
results <- do.call(rbind,lapply(split(z,list(z$scenario,z$method),drop=TRUE),summ))
write.csv(results,"automatic/summary.csv",row.names=FALSE)
sets <- list(shapes=c("linear","gaussian","anisotropic","bands","moons","rings",
            "spirals","heavy_t","density"),well_separated=c("G2","G3","G4"),
            null=c("normal","uniform","correlated"),wide="wide")
pair <- function(group,other){
 x <- z[z$scenario %in% sets[[group]],]
 y <- merge(x[x$method=="rotation",],x[x$method==other,],by=c("scenario","rep"))
 w <- sum(y$correct.x & !y$correct.y)
 l <- sum(y$correct.y & !y$correct.x)
 data.frame(group,other,n=nrow(y),rotation_correct=sum(y$correct.x),
    comparator_correct=sum(y$correct.y),rotation_only=w,comparator_only=l,
    difference=mean(y$correct.x-y$correct.y),
    p_exact=if(w+l==0) 1 else binom.test(w,w+l,p=.5)$p.value)
}
pairs <- do.call(rbind,lapply(names(sets),function(g)
  do.call(rbind,lapply(c("gap","silhouette"),function(m) pair(g,m)))))
pairs$p_holm <- p.adjust(pairs$p_exact,"holm")
write.csv(pairs,"automatic/paired.csv",row.names=FALSE)
print(pairs,row.names=FALSE)
