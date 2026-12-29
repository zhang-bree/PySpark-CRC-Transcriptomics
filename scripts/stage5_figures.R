# 全部论文图来自冻结结果，同时输出 PDF/SVG。
setwd(commandArgs(TRUE)[1])
.libPaths(c(Sys.getenv("CHEN_R_LIB", "env/R-library"),.libPaths()))
library(jsonlite)
d <- "results/extension/stage5"; l <- "data/derived/stage5"
rd <- function(n,dir=d) read.delim(file.path(dir,paste0(n,".tsv")),check.names=FALSE)
wr <- function(x,n) write.table(x,file.path(d,paste0(n,".tsv")),row.names=FALSE,sep="\t",quote=FALSE)
f <- file.path(d,"figures")
dir.create(f,showWarnings=FALSE)
draw <- function(n,plotter,w=8,h=5.5) {
 preview <- Sys.getenv("CHEN_STAGE5_PREVIEW")
 for(ext in c("pdf","svg",if(nzchar(preview)) "png")) {
    path <- file.path(f,paste0(n,".",ext))
    if(ext=="pdf") cairo_pdf(path,w,h) else if(ext=="svg") svg(path,w,h)
    else png(file.path(preview,paste0(n,".png")),width=w,height=h,units="in",res=90,type="cairo")
    tryCatch(plotter(),finally=dev.off())
 }
}
z <- rd("K_candidate_metrics")
st <- rd("K_stability")
v <- rd("PCA_variance")
lock <- fromJSON(file.path(d,"cluster_lock.json"))
pal <- c("#23678A","#B84B38","#607F43","#76579D","#B58029","#2F8985")
draw("H2_K_silhouette",function(){
 plot(z$K,z$silhouette,type="b",pch=19,col=pal[1],xlab="Number of clusters",ylab="Mean squared-Euclidean silhouette",
      main="TCGA | Cluster separation",xaxt="n")
 axis(1,at=z$K)
 if(!is.null(lock$K)) points(lock$K,z$silhouette[z$K==lock$K],pch=21,bg=pal[2],cex=1.65)
})
draw("H2_K_training_cost",function(){
 plot(z$K,z$cost,type="b",pch=19,col=pal[1],xaxt="n",xlab="Number of clusters",
      ylab="Within-cluster sum of squared distances",main="TCGA | KMeans training cost")
 axis(1,at=z$K)
})
draw("H2_K_stability",function(){
 aa <- subset(st,kind=="subsample")
 boxplot(ARI~K,aa,col="#D6E7F0",border=pal[1],ylim=range(c(0,1,aa$ARI)),ylab="Adjusted Rand index",
  xlab="Number of clusters",main="TCGA | 50 patient subsamples per K")
 abline(h=.7,col=pal[2],lty=2)
})
draw("H2_PCA_variance",function(){
 plot(v$PC,100*v$cumulative,type="b",pch=19,col=pal[1],ylab="Cumulative explained variance (%)",
     xlab="Principal components",main="TCGA | PCA explained variance",ylim=c(0,100))
 abline(h=80,col=pal[2],lty=2)
})
wide <- rd("TCGA_wide",l)
model <- fromJSON(file.path(d,"MLlib_preprocessing_model.json"))
genes <- model$feature_order
norm <- scale(as.matrix(wide[,genes]),center=model$scaler_mean,scale=model$scaler_std)
p <- norm%*%model$pca_loadings
if(is.null(lock$K)) {
 labels <- rep("Unselected",nrow(wide))
 grouping <- factor(rep("All primary tumors",nrow(wide)))
} else {
 cl <- rd("TCGA_clusters",l)
 labels <- paste0("Cluster ",cl$cluster[match(wide$patient_id,cl$patient_id)])
 grouping <- factor(labels)
}
points <- data.frame(PC1=p[,1],PC2=p[,2],cluster=labels)
wr(points,"PCA_plot_coordinates_no_ID")
draw("H2_PCA_scatter",function(){
 g <- factor(points$cluster)
 plot(points$PC1,points$PC2,pch=16,col=adjustcolor(pal[as.integer(g)],.65),cex=.72,
      xlab=sprintf("PC1 (%.1f%%)",100*v$variance[1]),ylab=sprintf("PC2 (%.1f%%)",100*v$variance[2]),
      main="TCGA | First two principal components")
 if(nlevels(g)>1) legend("topright",levels(g),col=pal,pch=16,bty="n")
})
if(!is.null(lock$K)) {
 means <- do.call(cbind,lapply(levels(grouping),function(g) colMeans(norm[grouping==g,,drop=FALSE])))
 rownames(means) <- genes; colnames(means) <- levels(grouping)
 wr(data.frame(gene=genes,means,check.names=FALSE),"H2_cluster_mean_heatmap_data")
 draw("H2_cluster_expression_heatmap",function(){
   o <- order(apply(means,1,sd),decreasing=TRUE)[seq_len(min(40,nrow(means)))]
   m <- means[rev(o),,drop=FALSE]
   par(mar=c(5,7,3,2))
   image(seq_len(ncol(m)),seq_len(nrow(m)),t(m),axes=FALSE,col=colorRampPalette(c("#23678A","white","#B84B38"))(51),
      zlim=c(-1.5,1.5),xlab="",ylab="",useRaster=FALSE,
      main="Mean standardized expression | 40 most variable cluster means")
   axis(1,at=seq_len(ncol(m)),labels=colnames(m));axis(2,at=seq_len(nrow(m)),labels=rownames(m),las=2,cex.axis=.62)
   mtext("Blue −1.5 | white 0 | red +1.5",side=1,line=3,cex=.8)
 },8.5,9)
}
draw("H2_cluster_counts",function(){
 size <- rd("K_cluster_sizes")
 if(!is.null(lock$K)) {
    size <- size[size$K==lock$K,]
    barplot(size$n,names.arg=paste0("Cluster ",size$cluster,"\n",round(100*size$fraction,1),"%"),col=pal,
      ylab="Patients",main=paste("TCGA | Locked K =",lock$K))
 } else {
    m <- xtabs(n~cluster+K,size)
    barplot(m,col=pal,ylab="Patients",xlab="Candidate K",main="TCGA | Candidate cluster sizes")
 }
})
if(file.exists(file.path(d,"H2_TCGA_KM.tsv"))) {
 km <- rd("H2_TCGA_KM"); r <- rd("H2_TCGA_at_risk"); logrank <- rd("H2_TCGA_logrank")
 draw("H2_TCGA_KM",function(){
  layout(matrix(1:2,ncol=1),heights=c(4.8,1.4))
  par(mar=c(4,4.5,3.5,1.5))
  xmax <- max(km$time); g <- unique(km$cluster); ticks <- c(0,365,1095,1825)
  plot(NA,xlim=c(0,xmax),ylim=c(0,1),xlab="Days since diagnosis",ylab="Overall survival probability",
       main="TCGA | Survival by locked cluster",xaxs="i",xaxt="n")
  axis(1,at=ticks)
  mtext(sprintf("Global log-rank P = %.7g",logrank$global_logrank),side=3,line=.25,cex=.84)
  for(i in seq_along(g)) {
     q <- km[km$cluster==g[i],]
     lines(c(0,q$time),c(1,q$survival),type="s",lwd=2,col=pal[i])
     lines(c(0,q$time),c(1,q$lo),type="s",lty=3,col=pal[i])
     lines(c(0,q$time),c(1,q$hi),type="s",lty=3,col=pal[i])
     points(q$time[q$censor>0],q$survival[q$censor>0],pch=3,col=pal[i],cex=.55)
  }
  legend("topright",c(sub("cluster=","Cluster ",g),"95% pointwise CI","Censoring"),
     col=c(pal[seq_along(g)],"grey40","grey40"),lty=c(rep(1,length(g)),3,NA),
     pch=c(rep(NA,length(g)+1),3),bty="n",cex=.82)
  par(mar=c(.5,4.5,.2,1.5),xpd=NA)
  plot.new();plot.window(xlim=c(0,xmax),ylim=c(0,length(g)+1.6),xaxs="i")
  text(-.086*xmax,length(g)+1.2,"At risk",font=2,cex=.8)
  text(ticks,length(g)+1.2,ticks,cex=.8)
  for(i in seq_along(g)) {
    q <- r[r$cluster==g[i],]
    text(-.086*xmax,length(g)+1.2-i,sub("cluster=","C",g[i]),col=pal[i],cex=.8)
    text(q$time,length(g)+1.2-i,q$risk,col=pal[i],cex=.8)
  }
 },8.5,7.4)
}
