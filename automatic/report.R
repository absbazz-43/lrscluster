read_auto <- function(n) read.csv(paste0("automatic/",n,".csv"))
a <- read_auto("summary")
w <- read_auto("weight_sensitivity")
box_runs <- read_auto("uniform_reference")
pairs <- read_auto("paired")
sc <- c("linear","gaussian","anisotropic","bands","moons","rings","spirals","heavy_t","density","G2","G3","G4","wide")
pretty <- c("Separated rectangles","Gaussian, moderate","Elongated","Parallel bands","Two moons","Rings","Spirals","Heavy tails","Unequal density","Gaussian, 2 groups","Gaussian, 3 groups","Gaussian, 4 groups","80 features, 60 rows")
getcol <- function(m,key,id=sc){
  b <- subset(a,method==m)
  b[[key]][match(id,b$scenario)]
}
f <- function(x) sprintf("%.3f",x)
counts <- function(m,id=sc) paste0(getcol(m,"exact",id),"/",getcol(m,"reps",id))
ink <- "#172F44"; muted <- "#435E71"; teal <- "#006E67"; light <- "#ECF3F5"; rule <- "#D3E0E4"; orange <- "#AE471F"
pdf("automatic/LRS_automatic_selection.pdf",width=8.5,height=11,pointsize=10,useDingbats=FALSE,title="Automatic cluster selection for LRS")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="Helvetica")
txt <- function(x,y,s,size=10,c=ink,b=FALSE,align=0){
 text(x,792-y,s,adj=c(align,.5),cex=size/10,col=c,font=if(b)2 else 1)
}
boxx <- function(x,y,w,h,c) rect(x,792-y-h,x+w,792-y,border=NA,col=c)
para <- function(y,s,sz=10,w=524,col=muted){
 z <- ""; lines <- character()
 for(t in strsplit(s," ",fixed=TRUE)[[1]]){
   new <- trimws(paste(z,t))
   if(strwidth(new,cex=sz/10)>w) { lines <- c(lines,z); z <- t } else z <- new
 }
 lines <- c(lines,z)
 for(i in seq_along(lines)) txt(44,y+(i-1)*sz*1.38,lines[i],sz,col)
}
page <- function(n,tag,title,desc){
 plot.new();plot.window(c(0,612),c(0,792))
 boxx(44,29,524,2,teal)
 txt(44,47,"LRS    /    AUTOMATIC SELECTION",9,teal,TRUE)
 txt(568,47,tag,9,muted,TRUE,1)
 txt(44,82,title,21,ink,TRUE)
 para(109,desc,10.5)
 boxx(44,750,524,1,rule)
 txt(44,766,"Linear Recursive Splitting     /     Reproducible R benchmark",8.5,muted)
 txt(568,766,sprintf("%02d    /    03",n),9,teal,TRUE,1)
}
headr <- function(y,s) txt(44,y,s,13,ink,TRUE)
tbl <- function(y,labels,heads,m,h=24,left=123,sz=9,heat=FALSE){
 w <- (524-left)/length(heads)
 boxx(44,y,524,h,ink)
 txt(51,y+h/2,"",sz,"white")
 for(j in seq_along(heads)) txt(44+left+(j-.5)*w,y+h/2,heads[j],sz,"white",TRUE,.5)
 for(i in seq_along(labels)){
   yy <- y+h*i
   boxx(44,yy,524,h,if(i%%2==1)light else "#FAFBFC")
   txt(51,yy+h/2,labels[i],sz,ink,TRUE)
   for(j in seq_along(heads)){
     x <- 44+left+(j-1)*w
     value <- m[i,j]
     if(heat && is.finite(value)){
       bg <- rgb(colorRamp(c("#F4F6F6","#AEDBD3","#006B66"))(max(0,min(1,value))),maxColorValue=255)
       boxx(x+.6,yy+.6,w-1.2,h-1.2,bg)
     }
     txt(x+w/2,yy+h/2,if(heat) f(value) else value,sz,
         if(heat && is.finite(value) && value>.74) "white" else ink,FALSE,.5)
   }
 }
}
page(1,"RECOVERY","Can LRS select its own cluster count?",
"Across 670 newly simulated datasets, three selectors used the same LRS split settings. We measured how often each recovered the generating count, then scored its assignments on 100 held-out rows.")
headr(157,"Exact count recovery and held-out adjusted Rand index")
tbl(173,pretty,c("True k","Rotation","Gap","Silhouette","ARI rot.","ARI gap","ARI sil."),
 cbind(getcol("rotation","true_k"),counts("rotation"),counts("gap"),counts("silhouette"),
 f(getcol("rotation","test_ARI")),f(getcol("gap","test_ARI")),f(getcol("silhouette","test_ARI"))),22,137,8.9)
para(502,"Each fraction counts exact matches. ARI measures agreement with the true labels, from chance at zero to perfect at one. A method can find the right number of groups while assigning observations incorrectly.")
headr(564,"Where the recursive test helps")
para(587,sprintf("On parallel bands, the rotation test recovered three groups in %s runs. Gap recovered them in %s and silhouette in %s. The rotation method keeps testing each child separately, even after a weak split elsewhere in the tree.",counts("rotation")[4],counts("gap")[4],counts("silhouette")[4]))
para(650,sprintf("Across the first nine shapes, rotation selected the generating count %d times out of 270. Gap did so %d times and silhouette %d times. Read these results alongside the single-cloud checks on page 2. Silhouette cannot choose one when a valid split exists.",sum(getcol("rotation","exact")[1:9]),sum(getcol("gap","exact")[1:9]),sum(getcol("silhouette","exact")[1:9])))
page(2,"CALIBRATION","When should the tree stop?",
"Choosing one group is a valid result. These checks use 100 independent datasets per cloud, each with 160 training observations and five variables. Smaller false-split counts are better.")
id <- c("normal","correlated","uniform")
headr(151,"False splits per 100 datasets")
tbl(168,c("Independent normal","Correlated normal","Uniform box"),c("Rotation","Gap","Silhouette","Uniform ref."),
 cbind(100-getcol("rotation","exact",id),100-getcol("gap","exact",id),100-getcol("silhouette","exact",id),c("--","--",sum(box_runs$k_hat>1))),25,172,9.5)
para(290,sprintf("The default reference assumes a single Gaussian population. On uniform data it split %d times. A matching independent-uniform reference split %d times on those same datasets. Choose the reference from the data-generating assumptions before fitting.",100-getcol("rotation","exact",id)[3],sum(box_runs$k_hat>1)))
headr(358,"Parametric bootstrap check")
ids <- c("linear","bands","G3","normal","correlated","uniform")
runs <- read_auto("replicates")
rr <- subset(runs,method=="rotation" & rep<=20)
tbl(375,c("Rectangles","Parallel bands","Gaussian, 3 groups","Normal","Correlated normal","Uniform box"),
 c("True k","Rotation correct","Bootstrap correct"),
 cbind(getcol("bootstrap","true_k",ids),paste0(vapply(ids,function(i)sum(rr$correct[rr$scenario==i]),numeric(1)),"/20"),counts("bootstrap",ids)),22,165,9)
para(550,"Both tests use the first 20 draws of these six conditions. Bootstrap uses Gaussian draws with 10% diagonal covariance shrinkage. This is a small sensitivity check.")
headr(607,"Sensitivity to the margin weight")
para(631,sprintf("With weights 0, 2, 5 and 10, the selected counts were %s for standardized Iris and %s for one unscaled three-band dataset. Iris has three recorded species. The algorithm sees only measurements. A significant split need not correspond to a species boundary.",paste(w$k[w$dataset=="iris"],collapse=", "),paste(w$k[w$dataset=="bands"],collapse=", ")))
para(704,"For the worked band example the default weight of 10 gave three groups and perfect agreement. This single example is separate from the 30-replicate panel.",9.3)
page(3,"METHOD","How a split is accepted",
"At each node, run the configured LRS search. Compare the returned score to reference scores that repeat the entire search. Only passing splits can enter the tree.")
headr(154,"1    Score the candidate")
para(178,"The score adds two terms. The first is the reduction in within-group sum of squares divided by the node total. The second is the projected empty gap divided by the projected standard deviation, multiplied by the margin weight and the balance factor 4 nL nR / m squared. The procedure uses the final score after any requested sparse or SVM refinement.")
headr(264,"2    Choose a single-cloud model")
para(288,"The rotation reference replaces the centered data's left singular vectors by an orthonormal frame drawn uniformly in the space perpendicular to the constant vector. This preserves the centered cross-product even when p exceeds n. Under independent Gaussian rows, conditioning on the mean and cross-product makes the root orientation exchangeable with the references. No covariance inverse is needed.")
headr(378,"3    Compare ranks and grow the tree")
para(402,"The rank p-value is (1 + number of reference scores at least as large) / (1 + planned draws). At a node with m of n rows the cutoff is 0.05 times (m - 1) / (n - 1). The budget increases if the smallest possible p-value would exceed the cutoff. Early stopping records bounds when rejection becomes impossible. Among passing candidates the tree prioritizes node total variation times the score.")
headr(491,"4    Interpret the selected count")
para(516,"The selected count equals one plus the number of executed splits. The root has a conditional Gaussian justification. Later nodes are selected using the data, so their tests are exploratory. No strong family-wise error guarantee is claimed. A single cloud with an unsuitable reference can split, and overlapping groups can be missed.")
headr(596,"Validation settings")
para(620,"The main panel uses a cap of six, margin weight 10, unscaled features, at least five rows per leaf, 99 initial rotation draws and 10 gap references. The user default is 199 draws with a cap of eight. The wide case has two informative features and separation eight. All estimates are design-specific. See AUTOMATIC.md for seeds, settings, limitations and prior work.")
para(709,"Related work includes Kimes et al. (2017), doi:10.1111/biom.12647, and Langsrud's rotation tests. This report evaluates an LRS implementation and makes no novelty claim.",9)
invisible(dev.off())
