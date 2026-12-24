# Standalone, base R. Reads the included results without refitting.
source("load_lrs.R")
source("study/design.R")
get_data <- function(n) read.csv(file.path("study/results",paste0(n,".csv")),na.strings=c("NA",""))
a <- get_data("by_condition")
raw <- get_data("fits")
mem <- get_data("memory")
st <- get_data("stability")
band <- get_data("band_sensitivity")
paired <- get_data("paired_grid_means")
o <- get_data("primary_means")
f <- function(x) ifelse(is.finite(x),sprintf("%.3f",x),"--")
pct <- function(x) sprintf("%.1f%%",100*x)
cell <- function(ids,m,v="test_ARI"){
 b <- a[a$method==m,]
 b[[v]][match(ids,b$id)]
}
mat <- function(ids,methods,v="test_ARI") sapply(methods,function(m)cell(ids,m,v))
ink <- "#172F44"; muted <- "#435E71"; teal <- "#006E67"; light <- "#ECF3F5"; rule <- "#D3E0E4"; orange <- "#AE471F"
pdf("study/LRS_benchmark.pdf",width=8.5,height=11,pointsize=10,useDingbats=FALSE,title="LRS clustering benchmark")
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
 txt(44,47,"LRS    /    SIMULATION STUDY",9,teal,TRUE)
 txt(568,47,tag,9,muted,TRUE,1)
 txt(44,82,title,21,ink,TRUE)
 para(109,desc,10.5)
 boxx(44,750,524,1,rule)
 txt(44,766,"Linear Recursive Splitting     /     Reproducible R benchmark",8.5,muted)
 txt(568,766,sprintf("%02d    /    08",n),9,teal,TRUE,1)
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
page(1,"FINDINGS","Where does LRS help?",
"Each method saw the same training and test rows within a replicate. Scores below average 60 structured conditions equally, with 30 replicates and 100 held-out rows per condition and replicate.")
headr(158,"Average agreement with the generating labels")
labs <- c(LRS="LRS",KM1="K-means, 1 start",KM10="K-means, 10 starts",KMpp="K-means++, 10 starts",DB_free="DBSCAN, free",DB_k="DBSCAN, guided",HDB_free="HDBSCAN, free",HDB_k="HDBSCAN, guided")
tbl(177,labs[o$method],c("Test ARI","Train ARI","Raw ARI","NMI","Noise","K correct"),
    cbind(f(o$test_ARI),f(o$train_ARI),f(o$raw_ARI),f(o$NMI),pct(o$noise_share),pct(o$correct_k)),25,145)
para(421,"ARI is the adjusted Rand index. A value of 1 means perfect agreement and 0 is the chance baseline. Raw ARI keeps density noise as one label. Train ARI and normalized mutual information (NMI) use completed labels. Test ARI evaluates each fitted assignment rule. K correct uses the count before assigning noise.",9.6)
headr(487,"LRS compared with K-means++")
v <- subset(paired,method=="KMpp")
para(510,sprintf("The average paired difference in test ARI (LRS minus K-means++) was %s, with an approximate 95%% Monte Carlo interval of [%s, %s]. LRS led by more than 0.05 in %d conditions, stayed within 0.05 in %d and trailed by more than 0.05 in %d.",f(v$delta),f(v$lo),f(v$hi),v$above_005,v$within_005,v$below_minus005))
headr(581,"Most promising use case")
para(604,sprintf("On elongated parallel bands, adding the margin term raised mean test ARI from %s to %s. On rings the same variant scored %s. The evidence supports testing the margin variant when clusters are separated by empty linear gaps. It does not justify using it for arbitrary shapes.",f(cell(38,"LRS")),f(cell(38,"LRS_margin")),f(cell(40,"LRS_margin"))))
para(689,"These averages describe the chosen grid. Several sweeps revisit the same baseline. Free density methods infer the group count. Guided versions use the target count for tuning. All four centroid and recursive entries above receive the true count.",9.5)
page(2,"GEOMETRY","Parallel gaps and curved boundaries",
"The plots use the first replicate of each two-dimensional design. Points are colored by their generating group. The table shows average held-out ARI over 30 replicates. Darker cells indicate better agreement.")
for(i in 1:4){
 id <- c(35,38,39,40)[i]
 d <- generate(design[id,],1)
 x0 <- 44+(i-1)*133
 boxx(x0,156,125,112,light)
 coord <- function(x) (x-min(x))/diff(range(x))
 points(x0+6+113*coord(d$x[,1]),792-262+100*coord(d$x[,2]),pch=16,cex=.48,col=c(teal,orange,"#5267AD")[d$y])
 txt(x0+62,280,c("Separated","Bands","Moons","Rings")[i],9,ink,TRUE,.5)
}
tbl(305,c("Separated","Gaussian","Elongated","Bands","Moons","Rings","Spirals","Heavy tails","Unequal density"),
 c("LRS","Margin","Lloyd","Parallel","KM++","DB free","HDB free","Spectral"),
 mat(35:43,c("LRS","LRS_margin","LRS_Lloyd","LRS_parallel","KMpp","DB_free","HDB_free","spectral")),24,98,8.6,TRUE)
para(567,"Margin uses weight 10. Lloyd refines the LRS centers with K-means. Parallel uses dynamic programming with a five-degree direction grid and weight 10. Spectral clustering assigns new points by the closest training example. Plot axes are independently rescaled for display. One spectral run failed on rings, so its mean uses 29 fits.")
headr(635,"Why the geometry matters")
para(659,"An LRS leaf is the intersection of half-spaces and is therefore convex. With one leaf per true group, two nested rings cannot be separated exactly. Even separated groups can be cut poorly if the first greedy split crosses a group. A later split cannot merge its pieces across branches.")
page(3,"SCALING","Sample size and predictor count",
"Each row changes one factor. The sample-size sweep has five predictors. The predictor sweep has 160 training rows and two signal features. All methods in the main sweep receive the original simulated units.")
headr(151,"Mean held-out ARI by training size")
tbl(168,paste("n =",design$n[1:8]),c("LRS","KM 1","KM 10","KM++","DB free","DB guided","HDB free","HDB guided"),mat(1:8,c("LRS","KM1","KM10","KMpp","DB_free","DB_k","HDB_free","HDB_k")),22,84,8.6,TRUE)
headr(395,"Mean held-out ARI as irrelevant variables accumulate")
tbl(411,paste("p =",design$p[9:15]),c("LRS","Sparse LRS","KM 1","KM 10","KM++","Sparse KM"),mat(9:15,c("LRS","LRS_sparse","KM1","KM10","KMpp","SparseKM")),23,94,9,TRUE)
para(618,"Sparse K-means uses a fixed L1 bound of 2. This design favors feature selection because only two coordinates carry signal. Sparse LRS restricts split directions, but scores variance gain across all coordinates.")
para(680,sprintf("At 100 predictors, rotating the same type of signal across all coordinates changed sparse K-means from %s to %s and LRS from %s to %s. The rotated sweep uses separate simulations.",f(cell(13,"SparseKM")),f(cell(20,"SparseKM")),f(cell(13,"LRS")),f(cell(20,"LRS"))))
page(4,"SENSITIVITY","When the margin changes the answer",
"The first table reuses the same 30 band datasets under different rotations. Scaling uses training means and standard deviations. Test data receive the identical transformation.")
headr(157,"Held-out ARI on three parallel bands")
br <- c("LRS","LRS_margin","KMpp","DB_free","HDB_free")
bb <- sapply(br,function(m){
  u <- band[band$method==m,]
  u$test_ARI[order(u$standardized,u$angle)]
})
tbl(176,c("0 degrees","30 degrees","45 degrees","0, scaled","30, scaled","45, scaled"),
    c("LRS","Margin","KM++","DB free","HDB free"),bb,22,126,9,TRUE)
para(353,"This is a follow-up on the original simulations. The generator places the bands along a long axis, so variance reduction favors cutting across the bands. The margin rewards the gaps between them. The six rows are paired transformations and are not six independent replications.")
headr(422,"What happens as other assumptions change?")
ids <- c(25,29,30,34,48,51,52,55,56,60)
tbl(439,c("Separation 2","Separation 8","No warp","Warp 2","Balanced","Imbalance 1.5","No outliers","10% outliers","Noise corr. 0","Noise corr. 0.99"),
    c("LRS","Margin","Lloyd","KM++","Ward","HDB free"),
    mat(ids,c("LRS","LRS_margin","LRS_Lloyd","KMpp","ward","HDB_free")),21,126,9,TRUE)
para(694,"Read consecutive pairs. Outlier rows participate in fitting but have missing truth labels and are excluded from agreement scores. Correlation affects the noise predictors only.",9.5)
page(5,"CLUSTER COUNT","What if the group count is unknown?",
"Free DBSCAN and HDBSCAN use preset rules. Guided versions select the candidate closest to the true group count and break ties by reducing noise. They never use individual labels for tuning.")
headr(154,"Cluster-count recovery on two-dimensional shapes")
mt <- c("LRS_gap","DB_free","DB_k","HDB_free","HDB_k")
tbl(172,c("Separated","Gaussian","Elongated","Bands","Moons","Rings","Spirals","Heavy tails","Unequal density"),
    c("LRS gap","DB free","DB guided","HDB free","HDB guided"),
    mat(35:43,mt,"correct_k"),22,120,9,TRUE)
para(410,sprintf("Cells give the fraction recovering the true number of non-noise groups. Gap used 10 references and up to six leaves. It recovered the count in %d of 270 runs, so the known-count results should not be assumed to transfer to automatic selection.",round(30*sum(cell(35:43,"LRS_gap","correct_k")))))
headr(467,"No true subgroups")
u <- a[a$group=="null",]
u <- u[order(u$id,u$method),]
tbl(484,paste(ifelse(u$id==61,"Normal","Uniform"),c(DB_free="DBSCAN",HDB_free="HDBSCAN",LRS_gap="LRS gap")[u$method]),
    c("Zero groups","One group","2+ groups","Mean noise"),
    cbind(pct(u$no_clusters),pct(u$correct_k),pct(u$multiple_groups),pct(u$noise_share)),22,150,9)
para(661,"Zero groups means every observation was marked as noise. A one-group solution can also discard many observations. Fixed-count methods are omitted here. Forcing multiple groups would predetermine the answer. The null runs test whether the method splits a single cloud.",9.8)
page(6,"RESOURCES","Stability, runtime and memory",
"Elapsed times measure fitting, including parameter selection and assignment of training noise. They exclude test prediction and scoring. Concurrent jobs shared one Linux machine, so timing is indicative.")
headr(154,"Median fitting time in seconds over 30 runs")
timem <- c("LRS","KM10","KMpp","DB_free","DB_k","HDB_free","HDB_k")
times <- mat(1:8,timem,"median_seconds")
tbl(170,paste("n =",design$n[1:8]),c("LRS","KM 10","KM++","DB free","DB guided","HDB free","HDB guided"),
    matrix(ifelse(times<.001,"<0.001",f(times)),8),20,85,8.6)
headr(375,"Peak resident memory of a separate R process, MiB")
mi <- c(9,13,15,5,8)
mv <- sapply(timem,function(m){z<-mem[mem$method==m,];z$peak_RSS_MiB[match(mi,z$id)]})
tbl(392,c("160 x 5","160 x 100","160 x 500","1,000 x 5","10,000 x 5"),
    c("LRS","KM 10","KM++","DB free","DB guided","HDB free","HDB guided"),
    matrix(ifelse(is.na(mv),"--",sprintf("%.0f",mv)),length(mi)),20,85,8.6)
para(532,"Rows show training size x predictor count. Each entry is one first-replicate measurement including the R runtime, loaded packages and data. Startup memory can dominate small fits. See memory.csv for the baseline and R heap counters.",9.4)
headr(593,"Stability under 20% deletion")
ag <- function(m) mean(st$agreement[st$id %in% 35:43 & st$method==m],na.rm=TRUE)
para(615,sprintf("Mean agreement across the nine shapes was %s for LRS, %s for LRS-Margin and %s for K-means++. Each of ten replicates compares the full fit with a refit on an 80%% subset, using the common rows and a different initialization.",f(ag("LRS")),f(ag("LRS_margin")),f(ag("KMpp"))))
para(686,"Consistently returning one group can produce perfect stability. The accompanying stability table also reports agreement restricted to pairs where both partitions contain multiple groups.",9.5)
page(7,"DESIGN AND LIMITS","How to interpret this study",
sprintf("There are %s scheduled method fits on 1,860 datasets. The labels are simulated. Failed fits are logged and excluded from the corresponding means and paired comparisons.",format(nrow(raw),big.mark=",")))
headr(151,"Paired design")
para(172,"Every condition has 30 independent draws, with 100 held-out observations drawn jointly and split after shuffling. The default is 160 training rows, five predictors, three Gaussian groups, two signal dimensions and separation four. Conditions vary one factor at a time. Test ARI measures group recovery on the held-out rows without matching label numbers.")
headr(248,"Models and assignment rules")
para(269,"LRS uses minimum leaf size three, default search and no scaling in the main study. KM 1 and KM 10 use Lloyd iterations with one and ten random starts. KM++ uses ten distance-weighted starts. K-means and Ward use the nearest center on test data. Average, single and complete linkage and spectral clustering use the nearest labeled training observation. The test scores include these assignment choices.")
headr(361,"Density settings")
para(382,"DBSCAN uses minPts equal to p + 1 clipped to 4 through 10. Its free radius is the 90th percentile of training distances to neighbor minPts - 1. Guided percentiles are 50, 70, 80, 90, 95 and 99. HDBSCAN uses minPts 5 or searches 5, 10 and 15. Noise and test observations inherit the closest non-noise training label. If all are noise, a single fallback label is used only for completed scores.")
headr(473,"Coverage and uncertainty")
para(494,"Eight primary configurations cover every structured condition. Additional methods have narrower coverage, recorded in by_condition.csv. Silhouette and Davies-Bouldin use up to 1,000 common rows. Undefined scores are missing. Paired intervals use replicate differences within each condition. The grid interval combines their estimated variances across independent conditions with equal weights. It measures simulation uncertainty for this fixed grid.")
headr(594,"Research implications")
para(615,"Validate the band advantage on independent data with long, thin groups and uncertain spacing. Compare against alternative projection objectives using training-only tuning. Report both known-count recovery and unsupervised selection. These results do not establish novelty or a universal ranking.")
para(694,"The archive contains every run, seeds, tuning rules, method-specific coverage, failure logs, stability checks and the complete R analysis. See STUDY.md for a file map.",9.5)
page(8,"APPENDIX","All methods on the nine shapes",
"Mean held-out ARI across 30 replicates per shape. Spectral clustering has 29 successful fits on rings. The separate sparse K-means experiment uses the predictor, rotation and signal sweeps on page 3 and in the CSV files.")
methods_geo <- c("LRS","LRS_margin","LRS_parallel","LRS_sparse","LRS_SVM","LRS_full","LRS_Lloyd","LRS_gap",
   "KM1","KM10","KMpp","bisecting","pam","clara","fuzzy_cmeans","ward","hclust_average","hclust_single",
   "hclust_complete","mclust","spectral","DB_free","DB_k","HDB_free","HDB_k")
labels_geo <- c("LRS","LRS margin","LRS parallel","LRS sparse","LRS SVM","LRS full","LRS Lloyd","LRS gap",
    "K-means 1","K-means 10","K-means++","Bisecting","PAM","CLARA","Fuzzy C-means","Ward","Average linkage",
    "Single linkage","Complete linkage","Gaussian mixture","Spectral","DBSCAN free","DBSCAN guided","HDBSCAN free","HDBSCAN guided")
tbl(156,labels_geo,c("Linear","Gaussian","Elong.","Bands","Moons","Rings","Spirals","Heavy t","Density"),
    t(mat(35:43,methods_geo)),20,106,8.3,TRUE)
para(696,"Linear = disjoint rectangles. Elong. = elongated Gaussian groups. Heavy t = Student t errors. Density = unequal within-group spread. Free methods and LRS gap estimate the count. All other methods receive the count directly or use it for tuning.",9.3)
invisible(dev.off())
