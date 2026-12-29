# 直接读取本轮计算表并生成矢量图。
setwd(commandArgs(TRUE)[1]);d<-"results/extension/stage6";dir.create(file.path(d,"figures"),showWarnings=FALSE)
rd<-function(n)read.delim(file.path(d,paste0(n,".tsv")),check.names=FALSE)
draw<-function(n,fun,w=8,h=5.6){
 for(ext in c("pdf","svg")){
  p<-file.path(d,"figures",paste0(n,".",ext))
  if(ext=="pdf") cairo_pdf(p,w,h) else svg(p,w,h)
  tryCatch(fun(),finally=dev.off())
 }
}
pal<-c("#23678A","#B84B38","#607F43","#76579D","#B58029","#2F8985","#86405C")
a<-rd("outer_performance"); x<-rd("external_IPCW_AUC"); cex_ex<-rd("external_C_index")
km<-rd("external_KM")
sam<-rd("internal_summary")
v<-rd("internal_feature_frequency")
logrank<-rd("external_logrank")
at<-rd("external_KM_at_risk")
draw("batch_cluster_concordance",function(){
 a<-rd("TCGA_batch_adjusted_cluster_overlap")
 m<-xtabs(n~main_cluster+other_cluster,a)
 par(mar=c(5,5,3,1))
 image(1:3,1:3,m,col=colorRampPalette(c("#F7FBFF","#23678A"))(35),axes=FALSE,
       xlab="Original cluster",ylab="Plate-adjusted cluster (pre-mapping)",main="TCGA | Batch sensitivity")
 axis(1,1:3,rownames(m));axis(2,1:3,colnames(m),las=1)
 for(i in 1:3)for(j in 1:3)text(i,j,m[i,j],col=if(m[i,j]>.6*max(m))"white" else "#172436")
})
p<-rd("LASSO_path_final_internal")
draw("LASSO_coefficient_path",function(){
 g<-split(p,p$gene)
 plot(range(log10(p$lambda)),range(p$beta),type="n",xlab="log10 lambda",ylab="Coefficient",
  main="TCGA | LASSO-Cox coefficient paths")
 for(i in seq_along(g)) lines(log10(g[[i]]$lambda),g[[i]]$beta,col=adjustcolor(pal[(i-1)%%7+1],.45))
})
cv<-rd("inner_tuning")
draw("LASSO_cross_validation",function(){
 z<-subset(cv,phase=="final_internal" & method=="LASSO")
 means<-aggregate(AUC~parameter,z,mean); errs<-aggregate(AUC~parameter,z,function(x)sd(x)/sqrt(length(x)))
 plot(log10(means$parameter),means$AUC,type="b",pch=19,col=pal[1],xlab="log10 lambda",ylab="Mean inner-fold AUC",
  main="TCGA | Five-fold tuning at 1095 days",ylim=range(c(means$AUC-errs$AUC,means$AUC+errs$AUC)))
 segments(log10(means$parameter),means$AUC-errs$AUC,log10(means$parameter),means$AUC+errs$AUC,col="grey60")
 sel<-subset(rd("selected_hyperparameters"),phase=="final_internal")
 abline(v=log10(c(sel$lambda_min,sel$lambda_1se)),col=pal[2:3],lty=2)
 legend("topleft",c("Maximum mean","1-SE"),col=pal[2:3],lty=2,bty="n")
})
draw("RSF_OOB_error",function(){
 z<-rd("RSF_OOB_curve_final_internal")
 plot(z$trees,z$OOB_C_error,type="b",pch=19,col=pal[1],xlab="Trees",ylab="Out-of-bag 1 minus C",
      main="TCGA | Full-model RSF with fixed hyperparameters")
})
draw("RSF_variable_importance",function(){
 q<-rd("RSF_importance_final_internal_0")
 q<-tail(q[order(q$importance),],15)
 par(mar=c(4.5,7,3,1))
 barplot(q$importance,names.arg=q$gene,las=1,horiz=TRUE,col=pal[1],xlab="OOB permutation importance",
  main="TCGA | Highest RSF variable importance")
})
draw("internal_AUC_by_time",function(){
 z<-sam[!is.na(sam$mean_auc),]
 mm<-unique(z$model)
 plot(NA,xlim=c(300,2000),ylim=range(z$mean_auc,na.rm=TRUE)+c(-.035,.035),
    xaxt="n",xlab="Days",ylab="Mean fold IPCW AUC",main="TCGA | Nested validation")
 axis(1,at=c(365,1095,1825))
 for(i in seq_along(mm)) {
   q<-z[z$model==mm[i],];lines(q$day,q$mean_auc,type="b",pch=19,col=pal[i])
 }
 legend("bottomleft",mm,col=pal,lty=1,pch=19,bty="n",cex=.77)
})
draw("internal_fold_AUC_distribution",function(){
 z<-subset(a,day==1825)
 par(mar=c(5,4.5,3,1))
 z$model <- factor(z$model,levels=c("M0","M1","M2","M3","M3_1se","M4","R7A_historical"),labels=c("M0","M1","M2","M3","M3 1-SE","M4","R7A hist."))
 boxplot(AUC~model,z,col="#D7E7F0",border=pal[1],las=1,xlab="Model",ylab="1825-day IPCW AUC",
       main="TCGA | Paired outer test folds",cex.axis=.8)
})
draw("model_C_index",function(){
 z<-subset(a,day==1825)
 par(mfrow=c(1,2),mar=c(7,4,3,1))
 boxplot(C_index~model,z,las=2,col="#D7E7F0",main="TCGA | Outer folds",ylab="Harrell C-index",cex.axis=.75)
 j<-seq_len(nrow(cex_ex)); y<-cex_ex$C_index
 plot(j,y,ylim=range(cex_ex$C_lo,cex_ex$C_hi),xaxt="n",pch=19,ylab="Harrell C-index",xlab="",
      main="GSE39582 | Exploratory OS")
 segments(j,cex_ex$C_lo,j,cex_ex$C_hi,col=pal[1]);axis(1,j,cex_ex$model,las=2,cex.axis=.75)
},10,5.5)
draw("external_ROC_1825",function(){
 z<-subset(rd("external_ROC_coordinates"),day==1825)
 m<-intersect(c("T-A","T-B","M1","M2","M3","M4"),unique(z$model))
 plot(NA,xlim=c(0,1),ylim=c(0,1),asp=1,xlab="False positive rate",ylab="True positive rate",
      main="GSE39582 | Exploratory 1825-day IPCW ROC")
 abline(0,1,col="grey70")
 labs<-character()
 for(i in seq_along(m)){
   q<-z[z$model==m[i],]
   lines(q$FPR,q$TPR,lwd=2,col=pal[i])
   labs[i]<-sprintf("%s AUC %.3f",m[i],x$auc[x$model==m[i]&x$day==1825])
 }
 legend("bottomright",labs,col=pal,lty=1,lwd=2,bty="n",cex=.8)
})
for(n in intersect(c("T-A","T-B","M2","M3","M4","H2_external"),unique(km$model))) {
 draw(paste0("external_KM_",n),function(){
  u<-km[km$model==n,]; rr<-at[at$model==n,]; group<-unique(u$group)
  layout(matrix(1:2,ncol=1),heights=c(4.5,1.5))
  par(mar=c(4,4.5,3.5,1.2))
  xmax<-max(u$day); ticks<-c(0,365,1095,1825)
  plot(NA,xlim=c(0,xmax),ylim=c(0,1),xaxs="i",xaxt="n",xlab="Published OS time (days after unit conversion)",
      ylab="Overall survival",main=paste(n,"| GSE39582 exploratory OS"))
  axis(1,at=ticks)
  mtext(sprintf("Log-rank P = %.7g",logrank$logrank[logrank$model==n]),side=3,line=.25,cex=.8)
  for(j in seq_along(group)){
   q<-u[u$group==group[j],]
   lines(c(0,q$day),c(1,q$KM),type="s",col=pal[j],lwd=2)
   lines(c(0,q$day),c(1,q$lo),type="s",col=pal[j],lty=3)
   lines(c(0,q$day),c(1,q$hi),type="s",col=pal[j],lty=3)
   points(q$day[q$censor>0],q$KM[q$censor>0],col=pal[j],pch=3,cex=.55)
  }
  legend("topright",c(sub("group=","",group),"95% pointwise CI","Censored"),
      col=c(pal[seq_along(group)],"grey40","grey40"),lty=c(rep(1,length(group)),3,NA),
      pch=c(rep(NA,length(group)+1),3),bty="n",cex=.8)
  par(mar=c(.5,4.5,.2,1.2),xpd=NA)
  plot.new();plot.window(xlim=c(0,xmax),ylim=c(0,length(group)+1.5),xaxs="i")
  text(-.07*xmax,length(group)+1.25,"At risk",font=2,cex=.76);text(ticks,length(group)+1.25,ticks,cex=.76)
  for(j in seq_along(group)){
    z<-rr[rr$group==group[j],]
    text(-.07*xmax,length(group)+1.25-j,sub("group=","",group[j]),cex=.76,col=pal[j])
    text(z$day,length(group)+1.25-j,z$at_risk,cex=.76,col=pal[j])
  }
 },8.5,7.3)
}
draw("final_research_workflow",function(){
 plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
 y<-c(.86,.64,.42,.20)
 texts<-c("Discovery cohorts | 202 shared DEGs","TCGA | Reproduction and expression-only K = 3",
   "TCGA | Nested survival validation and frozen transfer models","GSE39582 | Label-free adaptation and exploratory OS evaluation")
 for(i in 1:3) arrows(.5,y[i]-.077,.5,y[i+1]+.077,length=.09,col="#566982")
 for(i in 1:4){rect(.13,y[i]-.065,.87,y[i]+.065,col="#E9F1F7",border=pal[1]);text(.5,y[i],texts[i],cex=.85)}
 title("Chen 2019 reproduction and extensions")
})

