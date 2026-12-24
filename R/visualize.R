# Graphics for recursive LRS. All positions use original units except PCA.
.ink <- "#173551"
.pal <- function(k) if(k<=8) c("#1464AC","#CE571C","#008473","#8548A6","#A77A00","#AB335D","#4D7562","#545077")[seq_len(k)] else grDevices::hcl.colors(k,"Dynamic")
.style <- function(cols=1) {
  old <- par(no.readonly=TRUE)
  par(mfrow=c(1,cols),mar=c(5.6,4.5,5.1,1.6),las=1,bty="n",mgp=c(2.6,.7,0),
      col.axis="#50677B",col.lab=.ink,fg=.ink,cex.axis=.85,cex.lab=.94)
  old
}
.heading <- function(title,note=""){
  mtext(title,3,line=3.1,adj=0,font=2,col=.ink,cex=1.15)
  mtext(note,3,line=1.65,adj=0,col="#48647A",cex=.84)
}
.key <- function(lab,colors){
  at <- seq(.04,.96,length.out=length(lab)+1)
  for(i in seq_along(lab)) mtext(lab[i],3,line=.3,adj=mean(at[i:(i+1)]),
      col=colors[i],cex=min(.86,6/length(lab)),font=2)
}
.pad <- function(x) range(x)+c(-1,1)*max(diff(range(x))*.09,1e-6)
.xy <- function(x,j) {
  if(is.character(j)) j <- match(j,colnames(x))
  if(length(j)!=2 || anyNA(j) || anyDuplicated(j) || !all(j %in% seq_len(ncol(x)))) stop("Choose two distinct columns.")
  x[,j,drop=FALSE]
}
.frame <- function(x,limits=x){
  plot(NA,xlim=.pad(limits[,1]),ylim=.pad(limits[,2]),xlab=colnames(x)[1],ylab=colnames(x)[2],xaxs="i",yaxs="i")
  grid(col="#E5EBEF",lty=1)
}
.dots <- function(x,col) points(x[,1],x[,2],pch=21,bg=grDevices::adjustcolor(col,.85),col="white",lwd=.65,cex=1.08)
.groups <- function(fit) .key(paste("Group",seq_len(fit$achieved_k)),.pal(fit$achieved_k))
.star <- function(z,g) {
  points(z[,1],z[,2],pch=23,bg="#FFDC55",col=.ink,cex=2.5,lwd=1.4)
  points(z[,1],z[,2],pch=8,col=.ink,cex=1)
  text(z[,1],z[,2],paste0("G",g),pos=3,offset=.95,font=2,col=.ink,cex=.8,xpd=NA)
}
plot_clusters <- function(fit,x,features=1:2){
  old <- .style(2); on.exit(par(old))
  z <- .xy(aligned_features(fit,x),features)
  g <- predict(fit,x)
  .frame(z); .heading("Original observations",paste(nrow(z),"rows before coloring"))
  .dots(z,"#628195")
  .frame(z); .heading("Fitted groups",sprintf("Assignments use all %d features",length(fit$feature_names)))
  .groups(fit); .dots(z,.pal(fit$achieved_k)[g])
  invisible(g)
}
plot_comparison <- function(fit,test,truth,features=1:2){
  old <- .style(2); on.exit(par(old))
  z <- .xy(aligned_features(fit,test),features)
  if(length(truth)!=nrow(z)||anyNA(truth)) stop("Provide one known label per row.")
  y <- factor(truth); g <- predict(fit,test)
  .frame(z); .heading("Known labels","Colors identify reference classes")
  cc <- grDevices::hcl.colors(nlevels(y),"Dark 3")
  .key(levels(y),cc); .dots(z,cc[y])
  .frame(z); .heading("Predicted groups",sprintf("Adjusted Rand index = %.3f",adjusted_rand(y,g)))
  .groups(fit); .dots(z,.pal(fit$achieved_k)[g])
  invisible(table(y,g))
}
# Clip a convex polygon at a learned half-plane. Recursion confines each
# boundary to its parent's region, including when training used scaling.
.clip <- function(poly,d) {
  out <- poly[FALSE,,drop=FALSE]
  for(i in seq_len(nrow(poly))){
    j <- i %% nrow(poly)+1L
    if(d[i]<=0) out <- rbind(out,poly[i,])
    if((d[i]<=0)!=(d[j]<=0)) out <- rbind(out,poly[i,]+(poly[j,]-poly[i,])*d[i]/(d[i]-d[j]))
  }
  out
}
plot_boundary <- function(fit,train,new_data=NULL){
  old <- .style(); on.exit(par(old))
  x <- aligned_features(fit,train)
  if(ncol(x)!=2 || !inherits(fit,"recursive_linear")) stop("Use a two-feature recursive fit for exact boundaries. Use plot_pca for more features.")
  z <- if(!is.null(new_data)) aligned_features(fit,new_data)
  .frame(x,rbind(x,z))
  .heading("Where the model splits",if(is.null(z)) "Black lines separate fitted regions." else "Stars mark new rows. G gives the assigned group.")
  .groups(fit)
  u <- par("usr"); pal <- .pal(fit$achieved_k)
  regions <- vector("list",fit$achieved_k)
  paint <- function(id,p){
    if(nrow(p)<3) return(NULL)
    node <- fit$nodes[[id]]
    if(is.null(node)){
      g <- fit$leaf_labels[id]
      regions[[g]] <<- p
      polygon(p[,1],p[,2],col=grDevices::adjustcolor(pal[g],.14),border="#111D28",lwd=1.6)
    } else {
      colnames(p) <- fit$feature_names
      d <- drop(sweep(model_space(fit,p),2,node$origin) %*% node$normal)-node$threshold
      paint(node$children[1],.clip(p,d))
      paint(node$children[2],.clip(p,-d))
    }
  }
  paint(1,cbind(u[c(1,2,2,1)],u[c(3,3,4,4)]))
  .dots(x,pal[predict(fit,x)])
  if(!is.null(z)) .star(z,predict(fit,z))
  invisible(regions)
}
plot_pca <- function(fit,train,new_data=NULL){
  old <- .style(); on.exit(par(old))
  x <- model_space(fit,train)
  if(min(dim(x))<2||sum(apply(x,2,stats::var))==0) stop("PCA requires variation and at least two rows and features.")
  pc <- stats::prcomp(x,rank.=2)
  a <- pc$x[,1:2,drop=FALSE]
  b <- if(!is.null(new_data)) predict(pc,model_space(fit,new_data))[,1:2,drop=FALSE]
  colnames(a) <- sprintf("PC%d (%.1f%%)",1:2,100*pc$sdev[1:2]^2/sum(pc$sdev^2))
  .frame(a,rbind(a,b))
  .heading("Groups in a PCA projection","PCA uses training data. Overlap here can hide separation in other dimensions.")
  .groups(fit); .dots(a,.pal(fit$achieved_k)[predict(fit,train)])
  if(!is.null(b)) .star(b,predict(fit,new_data))
  invisible(list(pca=pc,training=a,new=b))
}
plot_prediction <- function(fit,train,new_data){
  if(length(fit$feature_names)==2) plot_boundary(fit,train,new_data) else plot_pca(fit,train,new_data)
  invisible(predict(fit,new_data))
}
plot_tree <- function(fit,new_data=NULL){
  if(!inherits(fit,"recursive_linear")) stop("Use a recursive model.")
  old <- .style(); on.exit(par(old))
  k <- fit$achieved_k; ids <- seq_len(2*k-1)
  xx <- yy <- sizes <- numeric(length(ids)); i <- 0
  visit <- function(id,level){
    yy[id] <<- -level
    if(fit$leaf_labels[id]>0){
      i <<- i+1; xx[id] <<- i; sizes[id] <<- sum(fit$cluster==fit$leaf_labels[id])
    } else {
      ch <- fit$nodes[[id]]$children
      for(j in ch) visit(j,level+1)
      xx[id] <<- mean(xx[ch]); sizes[id] <<- sum(sizes[ch])
    }
  }
  visit(1,0)
  path <- integer()
  if(!is.null(new_data)){
    g <- predict(fit,new_data)
    if(length(g)!=1) stop("Use a single row to trace a path.")
    id <- which(fit$leaf_labels==g)
    while(id>0){path <- c(id,path);id <- fit$parent_of[id]}
  }
  plot(xx,yy,type="n",xlim=c(.45,k+.55),ylim=c(min(yy)-.5,.5),axes=FALSE,ann=FALSE)
  .heading("How the tree assigns a group",if(length(path)) "Gold marks the prediction path. N = node ID. G = final group. Counts are training rows." else "Left follows a true rule. Right follows a false rule. See explain_splits(fit).")
  for(j in ids[-1]){
    p <- fit$parent_of[j]
    segments(xx[p],yy[p],xx[j],yy[j],col=if(j %in% path)"#D88B00" else "#B9C9D4",lwd=if(j %in% path)4 else 2)
  }
  for(j in ids){
    g <- fit$leaf_labels[j]
    w <- min(.42,1.8*strwidth("G10")); h <- min(.31,1.6*strheight("T"))
    rect(xx[j]-w,yy[j]-h,xx[j]+w,yy[j]+h,col=if(g>0).pal(k)[g] else .ink,
         border=if(j %in% path)"#FFB627" else NA,lwd=3)
    text(xx[j],yy[j],sprintf("%s%d\nn=%d",if(g>0)"G" else "N",if(g>0)g else j,sizes[j]),col="white",font=2,cex=min(.86,8/k,6/(1-min(yy))))
  }
  invisible(path)
}
plot_selection <- function(fit){
  d <- fit$selection_table
  if(is.null(d)) stop("Fit recursive LRS with k='auto' first.")
  old <- .style(); on.exit(par(old))
  n <- nrow(d); y <- rev(seq_len(n))
  plot(0,type="n",xlim=c(0,1),ylim=c(.4,n+.7),axes=FALSE,ann=FALSE,xaxs="i")
  .heading(paste("Why the model kept",fit$achieved_k,if(fit$achieved_k==1)"group" else "groups"),
           "A split passes when its p-value is at or below its cutoff. A range shows an unfinished test.")
  cols <- c(.015,.17,.34,.56,.80)
  labels <- c("Node","Rows","Cutoff","p or bounds","Decision")
  for(j in 1:5) text(cols[j],n+.5,labels[j],adj=0,font=2,col=.ink,cex=.9)
  for(i in seq_len(n)){
    if(i%%2==1) rect(0,y[i]-.39,1,y[i]+.39,col="#EFF5F8",border=NA)
    fmt <- function(v) if(is.na(v)) "-" else sprintf("%.4g",v)
    pv <- if(is.na(d$p_value[i])&&is.finite(d$p_low[i])) paste(fmt(d$p_low[i]),"to",fmt(d$p_high[i])) else fmt(d$p_value[i])
    row <- c(d$node[i],d$n[i],fmt(d$cutoff[i]),pv,d$status[i])
    for(j in 1:5) text(cols[j],y[i],row[j],adj=0,col=if(j==5 && row[j]=="split")"#007863" else .ink,font=if(j==5)2 else 1,cex=min(.9,14/n))
  }
  mtext("cap = cluster limit reached    /    too_small = insufficient rows    /    no_cut = no valid split",1,line=1,col=.ink,cex=.8)
  invisible(d)
}
plot_profile <- function(fit,train,top=10){
  old <- .style(); on.exit(par(old))
  a <- as.matrix(cluster_profile(fit,train,"standardized")[,-(1:3),drop=FALSE])
  j <- head(order(apply(abs(a),2,max),decreasing=TRUE),positive_integer(top,"top"))
  a <- a[,j,drop=FALSE]
  p <- ncol(a); k <- nrow(a); lim <- max(abs(a),1)
  ramp <- grDevices::colorRampPalette(c("#D76B38","#F8FAFB","#2983B8"))(101)
  plot(0,type="n",xlim=c(-.4*k,k+.5),ylim=c(.5,p+.5),axes=FALSE,ann=FALSE)
  .heading("What distinguishes each group?","Group means in training standard deviations. Orange is below average and blue is above.")
  for(i in 1:p){
    y <- p-i+1
    text(.37,y,substr(colnames(a)[i],1,23),adj=1,cex=.84,col=.ink)
    for(g in 1:k){
      v <- a[g,i]
      rect(g-.49,y-.48,g+.49,y+.48,border=NA,col=ramp[51+round(50*v/lim)])
      text(g,y,sprintf("%+.2f",v),font=2,col=if(abs(v)>.8*lim)"white" else .ink)
    }
  }
  axis(1,seq_len(k),paste("Group",seq_len(k)),tick=FALSE)
  invisible(a)
}
.widths <- function(x, cluster) {
  x <- as_features(x)
  if (length(cluster) != nrow(x) || anyNA(cluster)) stop("Supply one nonmissing cluster per row.")
  labels <- as.integer(factor(cluster))
  k <- max(labels)
  if (k < 2L || k >= nrow(x)) return(NA_real_)
  n <- nrow(x)
  sizes <- tabulate(labels, nbins = k)
  s <- numeric(n)
  # Compute Euclidean distances in bounded blocks, without a full n-by-n matrix.
  z <- sweep(x, 2L, colMeans(x))
  sq <- rowSums(z^2)
  block <- max(1L, min(256L, floor(1e6 / n)))
  for (start in seq.int(1L, n, by = block)) {
    ids <- seq.int(start, min(n, start + block - 1L))
    ds <- outer(sq, sq[ids], "+") - 2 * tcrossprod(z, z[ids, , drop = FALSE])
    # Resolve cancellation for near-coincident points.
    for (j in seq_along(ids)) {
      close <- which(ds[, j] <= 1e-10 * (sq + sq[ids[j]]))
      if (length(close)) ds[close, j] <- rowSums(sweep(z[close, , drop = FALSE], 2L, z[ids[j], ])^2)
    }
    sums <- rowsum(sqrt(pmax(ds, 0)), labels, reorder = TRUE)
    for (j in seq_along(ids)) {
      i <- ids[j]
      own <- labels[i]
      if (sizes[own] <= 1) next
      a <- sums[own, j] / (sizes[own] - 1)
      b <- min(sums[-own, j] / sizes[-own])
      if (max(a, b) > 0) s[i] <- (b - a) / max(a, b)
    }
  }
  s
}
plot_silhouette <- function(fit,train){
  old <- .style(); on.exit(par(old))
  g <- predict(fit,train); z <- model_space(fit,train)
  if(length(unique(g))<2 || length(unique(g))==length(g)){
    plot.new(); text(.5,.5,"Silhouette requires at least two groups and fewer groups than rows.")
    return(invisible(NULL))
  }
  w <- .widths(z,g); ix <- order(g,-w); y <- rev(seq_along(ix))
  plot(NA,xlim=c(-1,1),ylim=c(0,length(g)+1),xlab="Silhouette width",ylab="",yaxt="n")
  .heading(sprintf("Separation within groups   |   Mean %.3f",mean(w)),
           "Negative values indicate rows closer on average to another group. The dashed line marks the mean.")
  grid(nx=NULL,ny=NA,col="#E1E8EB")
  segments(0,y,w[ix],y,col=.pal(fit$achieved_k)[g[ix]],lwd=max(1,par("pin")[2]*72/length(g)))
  abline(v=0,col=.ink); abline(v=mean(w),col=.ink,lty=2,lwd=2)
  axis(2,tapply(y,g[ix],mean),paste0("G",sort(unique(g))),tick=FALSE)
  invisible(w)
}
# Draw the report from the already trained model. Only the two-variable
# teaching example uses a separate model, trained on the same training rows.
visualize_lrs <- function(fit,train,test,truth=NULL,features=1:2,
                          file="LRS_visuals.pdf",new_data=test[1,,drop=FALSE]){
  if(!inherits(fit,"recursive_linear")) stop("Supply a recursive fit.")
  if(!identical(as.integer(predict(fit,train)),as.integer(fit$cluster))) stop("Supply the original training rows in order.")
  x <- .xy(aligned_features(fit,train),features)
  if(nrow(new_data)!=1) stop("Choose one new row to trace.")
  grDevices::pdf(file,width=10,height=6.5,onefile=TRUE)
  on.exit(grDevices::dev.off())
  plot_clusters(fit,train,features)
  if(!is.null(truth)) plot_comparison(fit,test,truth,features)
  plot_prediction(fit,train,new_data)
  plot_tree(fit,new_data)
  if(!is.null(fit$selection_table)) plot_selection(fit)
  plot_profile(fit,train)
  plot_silhouette(fit,train)
  demo <- NULL
  if(length(fit$feature_names)>2 && nrow(x)>=6 && nrow(unique(x))>=3){
    demo <- lrs(x,k=3,standardize=TRUE,min_size=2,search="grid",angle_step=2,seed=42)
    plot_boundary(demo,x,.xy(aligned_features(fit,new_data),features))
    mtext("Separate two-feature example with requested K = 3. Its group IDs apply only to this page.",1,line=3.85,col="#9C4618",font=2,cex=.85)
  }
  invisible(list(group=predict(fit,new_data),demo=demo))
}

# Export a self-contained rotatable view. Use only numeric coordinates and
# group IDs in the HTML. Feature names are HTML-escaped before display.
plot_3d <- function(fit,train,features=1:3,file="LRS_3D.html",new_data=NULL){
  x <- aligned_features(fit,train)
  if(is.character(features)) features <- match(features,colnames(x))
  if(length(features)!=3 || anyNA(features)||anyDuplicated(features)||!all(features %in% seq_len(ncol(x)))) stop("Select three different features.")
  q <- if(!is.null(new_data)) aligned_features(fit,new_data)
  a <- rbind(x,q)[,features,drop=FALSE]
  y <- predict(fit,rbind(x,q))
  number <- function(z) formatC(z,digits=10,format="g",decimal.mark=".")
  rows <- sprintf("[%s,%s,%s,%d]",number(a[,1]),number(a[,2]),number(a[,3]),y)
  escape <- function(s) gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",s,fixed=TRUE),fixed=TRUE),fixed=TRUE)
  writeLines(c('<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>LRS | Explore predictions</title>
<style>body{font:16px system-ui;color:#173551;max-width:960px;margin:3vh auto;padding:0 4%}h1{font-size:27px;margin:8px 0}canvas{width:100%;background:#f0f5fa;touch-action:none;cursor:grab;border-radius:12px}button{padding:7px 14px;border:1px solid #abc;background:white;border-radius:5px}span{margin-right:20px;font-weight:bold}p{line-height:1.55}#info{font-weight:600;min-height:2em}</style>
<b>LRS &nbsp; / &nbsp; INTERACTIVE VIEW</b><h1>Where observations fall</h1>
Drag to rotate. Hover or tap a point for its values. Gold outlines identify new rows.
<p>',paste(paste(c("X","Y","Z"),escape(colnames(a)),sep=" = "),collapse=" &nbsp; / &nbsp; "),
'</p><div id="legend"></div><p><canvas width="1200" height="690"></canvas></p>
<div id="info" aria-live="polite"></div><button>Reset view</button>
<p>Each axis spans its own observed range. Read original units in the point details. Group assignments use every fitted feature.</p>
<script>',
paste0("const data=[",paste(rows,collapse=","),"],n=",nrow(x),",colors=[",paste(sprintf('"%s"',.pal(fit$achieved_k)),collapse=","),"];"),
r"(
const c=document.querySelector("canvas"),ctx=c.getContext("2d"),info=document.querySelector("#info");
colors.forEach((v,i)=>{let s=document.createElement("span");s.style.color=v;s.textContent="Group "+(i+1);document.querySelector("#legend").append(s)});
let lo=[0,1,2].map(j=>data.reduce((s,d)=>Math.min(s,d[j]),Infinity)),
hi=lo.map((_,j)=>data.reduce((s,d)=>Math.max(s,d[j]),-Infinity)),a,b,last,points;
function project([x,y,z]){
 let u=x*Math.cos(a)-y*Math.sin(a),v=x*Math.sin(a)+y*Math.cos(a);
 return [600+183*u,345-183*(z*Math.cos(b)+v*Math.sin(b)),v*Math.cos(b)-z*Math.sin(b)]
}
function draw(){
 ctx.clearRect(0,0,1200,690);ctx.font="bold 20px sans-serif";
 for(let j=0;j<3;j++){
 let p=[-1,-1,-1],q=project(p);p[j]=1.1;let t=project(p);
 ctx.beginPath();ctx.moveTo(...q.slice(0,2));ctx.lineTo(...t.slice(0,2));ctx.strokeStyle="#8098ab";ctx.lineWidth=2;ctx.stroke();ctx.fillStyle="#163750";ctx.fillText("XYZ"[j],t[0]+6,t[1]);
 }
 points=data.map((d,i)=>[...project(lo.map((l,j)=>hi[j]==l?0:2*(d[j]-l)/(hi[j]-l)-1)),i]).sort((p,q)=>Number(p[3]>=n)-Number(q[3]>=n)||p[2]-q[2]);
 for(let [x,y,z,i] of points){
 ctx.beginPath();ctx.arc(x,y,i>=n?13:8,0,7);ctx.fillStyle=colors[data[i][3]-1];ctx.fill();ctx.strokeStyle=i>=n?"#ffc120":"white";ctx.lineWidth=i>=n?6:1;ctx.stroke()
 }
}
function locate(e){
 let r=c.getBoundingClientRect(),x=(e.clientX-r.left)*1200/r.width,y=(e.clientY-r.top)*690/r.height;
 let hit=points.slice().reverse().find(p=>Math.hypot(p[0]-x,p[1]-y)<16);
 if(hit){let i=hit[3],d=data[i];info.textContent=(i>=n?"New row "+(i-n+1):"Training row "+(i+1))+"  /  Group "+d[3]+"  /  X, Y, Z = "+d.slice(0,3).join(", ")}
}
c.onpointerdown=e=>{last=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId);locate(e)};
c.onpointermove=e=>{if(last){a+=(e.clientX-last[0])*.01;b+=(e.clientY-last[1])*.01;last=[e.clientX,e.clientY];draw()}locate(e)};
c.onpointerup=c.onpointercancel=()=>last=null;
function reset(){a=.7;b=.42;draw();info.textContent=n<data.length?"New row 1 belongs to group "+data[n][3]:"Select a point."}
document.querySelector("button").onclick=reset;reset();
</script>)"),file)
  invisible(file)
}
