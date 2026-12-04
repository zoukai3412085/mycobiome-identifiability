#!/usr/bin/env Rscript
suppressMessages({library(ggplot2); library(patchwork); library(reshape2); library(vegan)})
B <- "."
M <- file.path(B,"data"); A <- file.path(B,"results")
OUT <- file.path(A,"figures_final"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
hosts <- c("pig","chicken","duck","dog","cat")
pal <- c(pig="#C8553D", chicken="#E8A33D", duck="#3A7CA5", dog="#6A994E", cat="#B5567A")
th <- theme_bw(base_size=8) +
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_line(linewidth=0.25, colour="grey90"),
        axis.text=element_text(colour="grey20", size=7), axis.title=element_text(size=8),
        strip.background=element_blank(), legend.key.size=unit(0.9,"lines"),
        plot.tag=element_text(size=10, face="bold"))
cnt <- read.delim(file.path(M,"species_counts.tsv"), row.names=1, check.names=FALSE)
gen <- read.delim(file.path(M,"genus_counts.tsv"), row.names=1, check.names=FALSE)
phy <- read.delim(file.path(M,"phylum_counts.tsv"), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(M,"metadata.tsv"), stringsAsFactors=FALSE)
meta <- meta[match(colnames(cnt), meta$sample),]
meta$host <- factor(meta$host, levels=hosts)
rel <- sweep(cnt,2,colSums(cnt),"/")

## ---------- Fig 1 ----------
d1 <- data.frame(host=meta$host, fungal=as.numeric(meta$fungal_reads), sp=colSums(cnt))
d1$spfrac <- d1$sp/d1$fungal*100
p1a <- ggplot(d1, aes(host, fill=host)) + geom_bar(stat="count", width=0.7, show.legend=FALSE) +
  geom_text(stat="count", aes(label=after_stat(count)), vjust=-0.35, size=2.6) +
  scale_fill_manual(values=pal) + th + expand_limits(y=c(0,290)) +
  labs(x=NULL, y="Samples", tag="a") + theme(axis.text.x=element_text(angle=30,hjust=1))
p1b <- ggplot(d1, aes(host, fungal/1e3, fill=host)) + geom_boxplot(width=0.6, outlier.size=0.3, linewidth=0.3, show.legend=FALSE) +
  scale_fill_manual(values=pal) + scale_y_log10() + th +
  labs(x=NULL, y=expression("Fungal reads per sample ("*10^3*")"), tag="b") +
  theme(axis.text.x=element_text(angle=30,hjust=1))
p1c <- ggplot(d1, aes(host, spfrac, fill=host)) + geom_boxplot(width=0.6, outlier.size=0.3, linewidth=0.3, show.legend=FALSE) +
  scale_fill_manual(values=pal) + th +
  labs(x=NULL, y="Species-level reads (% of fungal)", tag="c") +
  theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(OUT,"Fig1.png"), p1a|p1b|p1c, width=7.2, height=2.9, dpi=600)

## ---------- Fig 2 ----------
pr <- sweep(phy,2,colSums(phy),"/")*100
pr <- pr[order(-rowMeans(pr)),][1:5,]
d2a <- data.frame(phylum=rep(rownames(pr),ncol(pr)), sample=rep(colnames(pr),each=nrow(pr)),
                  val=as.vector(as.matrix(pr)))
d2a$host <- factor(meta$host[match(d2a$sample, meta$sample)], levels=hosts)
p2a <- ggplot(d2a, aes(host, val, fill=phylum)) + geom_boxplot(linewidth=0.25, outlier.size=0.2) +
  scale_fill_manual(values=c("#4A6FA5","#C8553D","#E8A33D","#6A994E","#9B8AC4")) + th +
  labs(x=NULL, y="Relative abundance (%)", fill=NULL, tag="a") +
  theme(legend.position="right", legend.text=element_text(size=6), axis.text.x=element_text(angle=30,hjust=1))
gr <- sweep(gen,2,colSums(gen),"/")*100
top <- rownames(gr)[order(-rowMeans(gr))][1:12]
d2b <- data.frame(genus=rep(top,ncol(gr)), val=as.vector(as.matrix(gr[top,])))
d2b$host <- factor(meta$host, levels=hosts)
d2b$genus <- factor(d2b$genus, levels=rev(top))
p2b <- ggplot(d2b, aes(host, genus, fill=val)) + geom_tile() +
  scale_fill_gradient(low="white", high="#7A2E1F", trans="sqrt", name="%") +
  th + labs(x=NULL, y=NULL, tag="b") +
  theme(axis.text.x=element_text(angle=30,hjust=1), axis.text.y=element_text(size=6, face="italic"),
        legend.key.height=unit(0.5,"lines"), legend.key.width=unit(0.35,"lines"))
al <- data.frame(host=meta$host, obs=specnumber(t(cnt)), sha=vegan::diversity(t(rel),"shannon"))
d2c <- rbind(data.frame(host=al$host, metric="Observed species", val=al$obs),
             data.frame(host=al$host, metric="Shannon index", val=al$sha))
p2c <- ggplot(d2c, aes(host, val, fill=host)) + geom_boxplot(width=0.62, outlier.size=0.25, linewidth=0.3, show.legend=FALSE) +
  facet_wrap(~metric, scales="free_y") + scale_fill_manual(values=pal) + th +
  labs(x=NULL, y=NULL, tag="c") + theme(axis.text.x=element_text(angle=30,hjust=1))
pc <- cmdscale(vegdist(t(rel), method="bray"), k=3, eig=TRUE)
eg <- pc$eig[pc$eig>0]
d2d <- data.frame(PC1=pc$points[,1], PC2=pc$points[,2], host=meta$host)
p2d <- ggplot(d2d, aes(PC1, PC2, colour=host)) + geom_point(size=0.55, alpha=0.45) +
  stat_ellipse(level=0.68, linewidth=0.35, show.legend=FALSE) + scale_colour_manual(values=pal) + th +
  labs(x=sprintf("PCo1 (%.1f%%)", 100*eg[1]/sum(eg)), y=sprintf("PCo2 (%.1f%%)", 100*eg[2]/sum(eg)),
       colour=NULL, tag="d") + theme(legend.position=c(0.86,0.82), legend.text=element_text(size=6),
       legend.background=element_rect(fill=alpha("white",0.7), colour=NA))
ggsave(file.path(OUT,"Fig2.png"), (p2a|p2b)/(p2c|p2d), width=7.2, height=5.6, dpi=600)

## ---------- Fig 4 ----------
dd <- read.delim(file.path(A,"distance_decomposition.tsv"), check.names=FALSE)
colnames(dd)[1] <- "metric"
dl <- melt(dd, id.vars="metric")
dl$grp <- factor(c("Within study","Between study,\nsame host","Between hosts")[match(dl$variable,c("same","cross_study","cross_host"))],
                 levels=c("Within study","Between study,\nsame host","Between hosts"))
# 归一化到"跨项目同宿主"=1 以跨度量可比
norm <- do.call(rbind, lapply(split(dl, dl$metric), function(x){ x$n <- x$value/x$value[x$variable=="cross_study"]; x }))
p4a <- ggplot(norm, aes(grp, n, fill=grp)) + geom_col(width=0.68, show.legend=FALSE) +
  geom_hline(yintercept=1, linetype="dashed", linewidth=0.3, colour="grey40") +
  facet_wrap(~metric, nrow=1) +
  scale_fill_manual(values=c("#9DB4C0","#5C8A9E","#C8553D")) + th +
  labs(x=NULL, y="Distance (relative to between-study,\nsame host)", tag="a") +
  theme(axis.text.x=element_text(angle=25,hjust=1,size=6))
vp <- read.delim(file.path(A,"variance_partition.tsv"))
vp$term <- factor(vp$term, levels=c("Host","Study"))
p4b <- ggplot(vp, aes(term, R2*100, fill=term)) + geom_col(width=0.6, show.legend=FALSE) +
  geom_text(aes(label=sprintf("%.1f%%", R2*100)), vjust=-0.5, size=2.8) +
  scale_fill_manual(values=c("#C8553D","#5C8A9E")) + th + ylim(0,62) +
  labs(x=NULL, y="Variance explained (%)", tag="b")
cen <- data.frame(stage=factor(c("Before centering","After centering"), levels=c("Before centering","After centering")),
                  r2=c(7.30, 0.03))
p4c <- ggplot(cen, aes(stage, r2, fill=stage)) + geom_col(width=0.55, show.legend=FALSE) +
  geom_text(aes(label=c("7.30%","0.03%")), vjust=-0.5, size=2.8) +
  scale_fill_manual(values=c("#5C8A9E","#D9D9D9")) + th + ylim(0,9) +
  labs(x=NULL, y=expression("Host "*R^2*" (%)"), tag="c") +
  theme(axis.text.x=element_text(angle=20,hjust=1))
pr2 <- data.frame(scheme=factor(c("Random CV","Leave-one-\nstudy-out"), levels=c("Random CV","Leave-one-\nstudy-out")),
                  acc=c(91.6,53.8), lo=c(NA,50.5), hi=c(NA,57.1))
p4d <- ggplot(pr2, aes(scheme, acc, fill=scheme)) + geom_col(width=0.55, show.legend=FALSE) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0.12, linewidth=0.3, na.rm=TRUE) +
  geom_hline(yintercept=20, linetype="dashed", linewidth=0.3, colour="grey40") +
  geom_text(aes(label=sprintf("%.1f%%",acc)), vjust=-0.5, size=2.8) +
  annotate("text", x=0.55, y=23, label="chance", size=2.2, colour="grey40") +
  scale_fill_manual(values=c("#9DB4C0","#C8553D")) + th + ylim(0,105) +
  labs(x=NULL, y="Host prediction accuracy (%)", tag="d")
ggsave(file.path(OUT,"Fig4.png"), (p4a)/(p4b|p4c|p4d), width=7.2, height=5.2, dpi=600)
cat("Fig1/2/4 完成\n")
