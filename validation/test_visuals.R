source("load_lrs.R")
local({
  pdf(tempfile(fileext=".pdf"),width=10,height=6.5)
  on.exit(dev.off())
  x <- iris[,3:4]
  for(std in c(FALSE,TRUE)){
    f <- lrs(x,k=3,standardize=std,seed=42)
    polys <- plot_boundary(f,x)
    for(i in 1:3){
      z <- polys[[i]]
      inside <- sweep(.8*z,2,.2*colMeans(z),"+")
      stopifnot(all(predict(f,inside)==i))
    }
    path <- plot_tree(f,x[1,,drop=FALSE])
    stopifnot(f$leaf_labels[tail(path,1)]==predict(f,x[1,,drop=FALSE]))
    stopifnot(abs(mean(plot_silhouette(f,x))-mean_silhouette(model_space(f,x),f$cluster))<1e-9)
    plot_profile(f,x)
  }
  f <- lrs(x,k="auto",k_max=1,seed=12)
  plot_selection(f)
  plot_boundary(f,x)
  plot_tree(f)
  plot_profile(f,x)
  plot_silhouette(f,x)
  set.seed(2026)
  z <- matrix(rnorm(40*80),40,80)
  wide <- lrs(z,k=3,standardize=TRUE,seed=102)
  stopifnot(plot_prediction(wide,z,z[1,,drop=FALSE])==wide$cluster[1])
  stopifnot(inherits(try(plot_boundary(wide,z),silent=TRUE),"try-error"))
  plot_profile(wide,z)
  cat("PASS: boundaries in original units, tree paths, silhouette, one group and wide PCA.\n")
})
