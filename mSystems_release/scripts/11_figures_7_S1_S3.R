#!/usr/bin/env Rscript
suppressMessages({library(ggplot2); library(patchwork); library(reshape2); library(vegan)})
B <- "."
M <- file.path(B,"data"); A <- file.path(B,"results")
OUT <- file.path(A,"figures_final"); S <- file.path(A,"figures_supp"); dir.create(S, showWarnings=FALSE, recursive=TRUE)
hosts <- c("pig","chicken","duck","dog","cat")
pal <- c(pig="#C8553D", chicken="#E8A33D", duck="#3A7CA5", dog="#6A994E", cat="#B5567A")
th <- theme_bw(base_size=8) +
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_line(linewidth=0.25, colour="grey90"),
        axis.text=element_text(colour="grey20", size=7), axis.title=element_text(size=8),
        strip.background=element_blank(), plot.tag=element_text(size=10, face="bold"))

## Fig 3 核心组
cs <- read.delim(file.path(A,"core_shared_abundance.tsv"), row.names=1, check.names=FALSE)
d3b <- data.frame(species=rep(rownames(cs),ncol(cs)), host=rep(colnames(cs),each=nrow(cs)),
                  val=as.vector(as.matrix(cs)))
d3b$species <- factor(d3b$species, levels=rev(rownames(cs)))
d3b$host <- factor(d3b$host, levels=hosts)
p3b <- ggplot(d3b, aes(host, species, fill=val)) + geom_tile() +
  scale_fill_gradient(low="white", high="#7A2E1F", name="%") + th +
  labs(x=NULL, y=NULL, tag="b") +
  theme(axis.text.y=element_text(size=5.2, face="italic"), axis.text.x=element_text(angle=30,hjust=1),
        legend.key.height=unit(0.5,"lines"), legend.key.width=unit(0.35,"lines"))
core <- data.frame(host=factor(hosts, levels=hosts), n=c(100,127,218,64,344))
p3a <- ggplot(core, aes(host, n, fill=host)) + geom_col(width=0.65, show.legend=FALSE) +
  geom_text(aes(label=n), vjust=-0.4, size=2.8) + scale_fill_manual(values=pal) + th +
  ylim(0,395) + labs(x=NULL, y="Core species (>=50% prevalence)", tag="a") +
  theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(OUT,"Fig3.png"), p3a | p3b, width=7.2, height=4.4, dpi=600)

## Fig 5 功能与网络
cz <- read.delim(file.path(A,"cazy_class_by_host.tsv"), check.names=FALSE)
czl <- melt(cz, id.vars="class"); czl$variable <- factor(czl$variable, levels=hosts)
czl$class <- factor(czl$class, levels=c("GT","GH","CBM","AA","CE","PL"))
p5a <- ggplot(czl, aes(class, value, fill=variable)) + geom_col(position="dodge", width=0.75) +
  scale_fill_manual(values=pal, name="Host") + scale_y_log10() + th +
  labs(x=NULL, y="Median CAZy hits per sample", tag="a") +
  theme(legend.position=c(0.82,0.78), legend.text=element_text(size=6))
nt <- read.delim(file.path(A,"network_topology.tsv"))
nt$host <- factor(nt$host, levels=c("global",hosts))
p5b <- ggplot(nt, aes(host, modularity, fill=host)) + geom_col(width=0.62, show.legend=FALSE) +
  geom_text(aes(label=sprintf("%.2f",modularity)), vjust=-0.4, size=2.6) +
  scale_fill_manual(values=c(global="#7F7F7F", pal)) + th + ylim(0,0.65) +
  labs(x=NULL, y="Modularity", tag="b") + theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(OUT,"Fig5.png"), p5a | p5b, width=7.2, height=3.2, dpi=600)

## Fig S1 累积曲线
ac <- read.delim(file.path(A,"accumulation_curve.tsv"))
ac$host <- factor(ac$host, levels=hosts)
ps1 <- ggplot(ac, aes(sites, richness, colour=host, fill=host)) + geom_line(linewidth=0.6) +
  geom_ribbon(aes(ymin=richness-sd, ymax=richness+sd), alpha=0.12, colour=NA) +
  scale_colour_manual(values=pal) + scale_fill_manual(values=pal) + th +
  labs(x="Number of samples", y="Cumulative species", colour=NULL) +
  theme(legend.position=c(0.8,0.25), legend.text=element_text(size=6))
ggsave(file.path(S,"FigS1.png"), ps1, width=3.6, height=3, dpi=600)

## Fig S2 留一研究
lo <- read.delim(file.path(A,"leave_one_study_out.tsv"))
los <- melt(lo[,c("study","jaccard_ratio","bray_ratio")], id.vars="study")
los$metric <- factor(ifelse(los$variable=="jaccard_ratio","Jaccard","Bray-Curtis"), levels=c("Jaccard","Bray-Curtis"))
ps2 <- ggplot(los, aes(metric, value, fill=metric)) + geom_boxplot(width=0.45, outlier.size=0.4, linewidth=0.3) +
  geom_hline(yintercept=1, linetype="dashed", linewidth=0.3, colour="grey40") +
  scale_fill_manual(values=c("#5C8A9E","#B5533C")) + th + ylim(0.94,1.14) +
  labs(x=NULL, y="Cross-host / cross-study distance ratio\n(leave-one-study-out)") +
  theme(legend.position="none")
ggsave(file.path(S,"FigS2.png"), ps2, width=3, height=3, dpi=600)

## Fig S3 功效
pw <- read.delim(file.path(A,"power_required.tsv"))
pw <- pw[!is.na(pw$n),]
pw$eff <- factor(sprintf("%.0f%% host variance", pw$vh*100), levels=sprintf("%.0f%% host variance", c(20,15,10,5)))
ps3 <- ggplot(pw, aes(k, n, colour=eff)) + geom_line(linewidth=0.6) + geom_point(size=0.9) +
  scale_colour_manual(values=c("#4A4A8A","#3A7CA5","#E8A33D","#C8553D"), name=NULL) + th +
  labs(x="Number of studies (fully crossed)", y="Samples per host per study") +
  theme(legend.position=c(0.62,0.75), legend.text=element_text(size=6))
ggsave(file.path(S,"FigS3.png"), ps3, width=3.6, height=3, dpi=600)
cat("Fig3/5 与 S1-S3 完成\n")
