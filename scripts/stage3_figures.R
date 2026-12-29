# 直接读取实测 TSV，生成第三阶段论文用矢量图及图源表。
source(file.path(commandArgs(trailingOnly=TRUE)[1],"scripts","stage3_common.R"),encoding="UTF-8")
red <- "#B04438"
blue <- "#286482"
gray <- "#657386"
outline <- "#CBD0D7"
enrichment <- read_tsv(file.path(main,"DAVID_GO_KEGG_full.tsv"))
for (key in c("p","BH_FDR","count")) enrichment[[key]] <- as.numeric(enrichment[[key]])
cats <- c("GO_BP","GO_CC","GO_MF","KEGG")
display <- do.call(rbind,lapply(cats,function(cat) {
    r <- enrichment[enrichment$category==cat & enrichment$count>2,]
    head(r[order(r$p,r$term_id),],6)
}))
write_tsv(display,file.path(main,"R4_figure_source.tsv"))
draw("R4_GO_KEGG",13,8.7,function() {
    par(mfrow=c(2,2),oma=c(3,0,2,0),mar=c(4,17,2.3,1.4),family="sans")
    for (cat in cats) {
        r <- display[display$category==cat,]
        x <- -log10(pmax(r$p,.Machine$double.xmin))
        y <- rev(seq_len(nrow(r)))
        color <- ifelse(r$p<.05,blue,gray)
        short <- ifelse(nchar(r$term)>49,paste0(substr(r$term,1,46),"..."),r$term)
        plot(NA,xlim=c(0,max(2,max(x))*1.2),ylim=c(.5,nrow(r)+.5),yaxt="n",
             xlab=expression(-log[10]~"DAVID EASE P"),ylab="",main=gsub("_"," ",cat,fixed=TRUE),
             bty="l",xaxs="i",cex.axis=.88)
        axis(2,at=y,labels=short,las=1,tick=FALSE,cex.axis=.72,line=-.25)
        abline(v=-log10(.05),lty=2,col=outline)
        segments(0,y,x,y,col=outline,lwd=1.5)
        points(x,y,pch=ifelse(r$BH_FDR<.05,19,1),col=color,lwd=1.5,cex=1.15)
        text(x,y,r$count,pos=4,cex=.8,col="#283349")
    }
    mtext("DAVID | 202 concordant DEGs | Homo sapiens default background",
          outer=TRUE,side=3,line=.45,font=2,cex=1.03)
    mtext("Labels are hit counts. Filled points have BH FDR < 0.05. Dashed line shows EASE P = 0.05.",
          outer=TRUE,side=1,line=1,cex=.85)
})

nodes <- read_tsv(file.path(main,"STRING_nodes.tsv"))
edges <- read_tsv(file.path(main,"STRING_edges.tsv"))
top <- read_tsv(file.path(main,"STRING_Degree_top10_layout.tsv"))
for (key in c("x","y","degree")) nodes[[key]] <- as.numeric(nodes[[key]])
edges$combined_score <- as.numeric(edges$combined_score)
nodes$color <- ifelse(nodes$direction=="up",red,blue)
stopifnot(nrow(nodes)==202L,all(edges$combined_score>=.4),all(c(edges$source,edges$target) %in% nodes$symbol))

plot_network <- function(nodes,edges,positions,subtitle,full) {
    key <- setNames(seq_len(nrow(nodes)),nodes$symbol)
    sx <- key[edges$source]
    tx <- key[edges$target]
    enabled <- nodes$interaction_status=="interacting"
    no_string <- nodes$interaction_status=="unmapped"
    viewport <- if (full) c(-1.18,1.78) else c(-1.32,1.32)
    par(mar=c(2.6,1.4,4.7,1.4),family="sans")
    plot(NA,xlim=viewport,ylim=c(-1.18,1.20),asp=1,axes=FALSE,
         xlab="",ylab="",main=if(full) "STRING functional interaction network" else "Degree Top 10 induced subnetwork")
    mtext(subtitle,side=3,line=.54,col="#41506A",cex=.85)
    if (full) {
        abline(v=1.16,col=outline,lty=2)
        text(1.5,1.10,"No interactions",cex=.72,col="#41506A")
    }
    segments(positions$x[sx],positions$y[sx],positions$x[tx],positions$y[tx],
             col=adjustcolor("#647589",alpha.f=if (full) .42 else .6),
             lwd=.35+1.8*(edges$combined_score-.4))
    points(positions$x,positions$y,pch=ifelse(no_string,4,ifelse(enabled,19,1)),
           cex=ifelse(enabled,.75+.14*sqrt(nodes$degree),.7),col=nodes$color)
    label_index <- if (full) which(nodes$degree_top10=="1") else seq_len(nrow(nodes))
    if (full) {
        points(positions$x[label_index],positions$y[label_index],pch=1,
               cex=.99+.14*sqrt(nodes$degree[label_index]),lwd=.95,col="#18263A")
    } else {
        dx <- positions$x*1.12
        dy <- positions$y*1.10
        text(dx,dy,nodes$symbol,font=2,cex=.83,col="#18263A",pos=ifelse(dx>0,4,2),offset=.15)
    }
    legend("bottom",c("Up","Down",if(full)c("Mapped isolate","Unmatched","Degree Top 10 ring")),
           col=c(red,blue,if(full)c(gray,gray,"#18263A")),pch=c(19,19,if(full)c(1,4,1)),
           horiz=TRUE,bty="n",cex=.82,inset=c(0,-.05),xpd=NA)
}
draw("R5_STRING_full_network",12.5,8.4,function() {
    plot_network(nodes,edges,nodes[c("x","y")],
                 sprintf("Homo sapiens | score >= 0.40 | %d input genes, %d interacting, %d edges",
                         nrow(nodes),sum(nodes$interaction_status=="interacting"),nrow(edges)),TRUE)
})
top_nodes <- nodes[match(top$symbol,nodes$symbol),]
top$x <- as.numeric(top$x)
top$y <- as.numeric(top$y)
top_edges <- edges[edges$source %in% top$symbol & edges$target %in% top$symbol,]
draw("R5_Degree_Top10_network",8.7,8.3,function() {
    plot_network(top_nodes,top_edges,top[c("x","y")],
                 sprintf("STRING functional score >= 0.40 | %d retained edges",nrow(top_edges)),FALSE)
})

roc_curves <- read_tsv(file.path(main,"ROC_curve_points.tsv"))
roc_curves$false_positive_rate <- as.numeric(roc_curves$false_positive_rate)
roc_curves$sensitivity <- as.numeric(roc_curves$sensitivity)
for (group in c("A_original","B_Degree")) {
    results <- read_tsv(file.path(main,paste0("ROC_",group,"_hubs.tsv")))
    group_label <- if (group=="A_original") "A | Chen et al. reported hub genes" else "B | current Degree Top 10"
    draw(paste0("R6_ROC_",group),13.3,6.6,function() {
        par(mfrow=c(2,5),mar=c(2.4,2.8,2.1,.7),oma=c(3.7,2,2.6,.15),family="sans")
        for (i in seq_len(nrow(results))) {
            row <- results[i,]
            d <- roc_curves[roc_curves$symbol==row$symbol,]
            plot(NA,xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",bty="l",
                 xlab="",ylab="",main=row$symbol,
                 xaxt="n",yaxt="n",cex.lab=.77,cex.main=1.05)
            axis(1,at=c(0,.5,1),cex.axis=.68,tck=-.03)
            axis(2,at=c(0,.5,1),cex.axis=.68,tck=-.03,las=1)
            abline(a=0,b=1,lty=2,col=outline)
            if (nrow(d)) lines(d$false_positive_rate,d$sensitivity,col=if(row$direction=="up") red else blue,lwd=1.85)
            label <- if (row$status=="ok") sprintf("AUC %.3f\n95%% CI %.3f to %.3f",as.numeric(row$auc),
                                                  as.numeric(row$ci_lower),as.numeric(row$ci_upper)) else "Not evaluable"
            text(.97,.16,labels=label,adj=c(1,.5),cex=.69,col="#18263A")
        }
        mtext(group_label,outer=TRUE,side=3,line=.9,font=2,cex=1.18)
        mtext("1 - specificity",outer=TRUE,side=1,line=1.1,cex=.82)
        mtext("Sensitivity",outer=TRUE,side=2,line=.65,cex=.82)
        mtext("TCGA tumor vs. normal tissue | 624 / 51 | apparent performance",
              outer=TRUE,side=1,line=2.2,cex=.76,col="#41506A")
    })
}

