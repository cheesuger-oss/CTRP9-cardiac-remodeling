#!/usr/bin/env Rscript

# R-only candidate redesigns for manuscript Figure 1 and Figure 6.
# Existing submission figures are not overwritten.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(svglite)
  library(ragg)
  library(png)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) normalizePath(args[[1L]]) else normalizePath(".")
revision_fig1 <- "--revision-fig1" %in% args
out <- if (revision_fig1) file.path(root, "analysis", "major_revision") else
  file.path(root, "analysis", "figure_set_redesign", "candidates")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pal <- c(
  ink = "#242A2E", neutral = "#7E8A8D", light = "#E8ECEC",
  rv = "#1677A8", rv_light = "#DCEEF5",
  ecm = "#009E73", ecm_light = "#DDF3EC",
  perturb = "#D55E00", perturb_light = "#F9E7D8",
  lv = "#8A63A8", lv_light = "#EDE5F3",
  conclusion = "#3A506B", conclusion_light = "#E2E9F0"
)

theme_pub <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = pal[["ink"]]),
      axis.ticks = element_line(linewidth = 0.35, colour = pal[["ink"]]),
      axis.text = element_text(colour = pal[["ink"]]),
      axis.title = element_text(colour = pal[["ink"]]),
      legend.position = "none",
      plot.title = element_text(size = 9.0, face = "bold", colour = pal[["ink"]],
                                margin = margin(b = 4)),
      plot.subtitle = element_text(size = 8.5, colour = pal[["neutral"]],
                                   margin = margin(b = 5)),
      plot.tag = element_text(size = 9, face = "bold", colour = pal[["ink"]]),
      plot.margin = margin(5, 7, 5, 7)
    )
}

save_bundle <- function(plot, stem, width_mm, height_mm, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h,
                   system_fonts = list(sans = "Arial"))
  print(plot)
  dev.off()
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h,
                       family = "Arial")
  print(plot)
  dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = h,
                 units = "in", res = dpi, compression = "lzw", background = "white")
  print(plot)
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h,
                units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()
  if (revision_fig1) return(invisible())
  img <- png::readPNG(paste0(stem, ".png"))
  rgb <- img[, , 1:3, drop = FALSE]
  grey <- 0.2126 * rgb[, , 1] + 0.7152 * rgb[, , 2] + 0.0722 * rgb[, , 3]
  alpha <- if (dim(img)[3] == 4) img[, , 4] else matrix(1, nrow(grey), ncol(grey))
  png::writePNG(array(c(grey, grey, grey, alpha), dim = c(nrow(grey), ncol(grey), 4)),
                paste0(stem, "_grayscale.png"), dpi = dpi)
}
# ---------------------------------------------------------------------------
# Figure 6 candidate: perturbation effect lollipops
# ---------------------------------------------------------------------------

aav <- read.delim(file.path(root, "data", "processed", "GSE219101_AAV_CTRP9.tsv"),
                  check.names = FALSE)
ko <- read.delim(file.path(root, "data", "processed", "GSE219101_WT_vs_KO.tsv"),
                 check.names = FALSE)

markers <- c("C1qtnf9", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Postn", "Tgfb1", "Nppa", "Acta1", "Myh6")
roles <- c(C1qtnf9 = "Target", Col1a1 = "Collagen", Col1a2 = "Collagen", Col3a1 = "Collagen",
           Fn1 = "Other", Postn = "Other", Tgfb1 = "Other", Nppa = "Other", Acta1 = "Other", Myh6 = "Other")

a <- aav[aav$mgi_symbol %in% markers, c("mgi_symbol", "logFC", "PValue", "FDR")]
names(a)[1:2] <- c("gene", "effect")
k <- ko[ko$SYMBOL %in% markers, c("SYMBOL", "log2FoldChange", "pvalue", "padj")]
names(k) <- c("gene", "effect", "PValue", "FDR")

prepare <- function(d, panel) {
  d <- d[match(markers, d$gene), ]
  d <- d[!is.na(d$gene) & !is.na(d$effect), , drop = FALSE]
  d$gene <- factor(d$gene, levels = rev(markers))
  d$role <- unname(roles[as.character(d$gene)])
  d$significant <- !is.na(d$FDR) & d$FDR < 0.05
  d$colour_key <- ifelse(d$gene == "C1qtnf9", "Target",
                         ifelse(d$role == "Collagen" & d$significant, "Collagen", "Other"))
  d$panel <- panel
  d
}

a <- prepare(a, "CTRP9 gain")
k <- prepare(k, "CTRP9 loss")
cols <- c(Target = pal[["rv"]], Collagen = pal[["perturb"]], Other = pal[["neutral"]])

effect_plot <- function(d, title, subtitle, xlim, caption = NULL) {
  ggplot(d, aes(x = effect, y = gene)) +
    geom_vline(xintercept = 0, linewidth = 0.45, colour = pal[["ink"]]) +
    geom_segment(aes(x = 0, xend = effect, yend = gene, colour = colour_key),
                 linewidth = 1.05, lineend = "round") +
    geom_point(aes(colour = colour_key, shape = significant), size = 2.3, stroke = 0.55) +
    scale_colour_manual(values = cols) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
    scale_x_continuous(limits = xlim, expand = expansion(mult = c(0.03, 0.06))) +
    labs(title = title, subtitle = subtitle, x = "log2 fold change", y = NULL,
         caption = caption) +
    theme_pub() +
    theme(axis.text.y = element_text(face = "plain"),
          plot.caption = element_text(size = 8.5, colour = pal[["perturb"]],
                                      hjust = 0, margin = margin(t = 5)))
}

p_gain <- effect_plot(
  a,
  "Transcript changes after CTRP9 gain",
  "AAV-CTRP9 versus AAV-luciferase; n=4 versus 3",
  c(-1.05, 1.95),
  "Collagen FDR: Col1a1 0.0024 | Col1a2 0.0054 | Col3a1 0.0081"
)

p_loss <- ggplot() +
  annotate("rect", xmin = 0.08, xmax = 0.92, ymin = 0.12, ymax = 0.88,
           fill = pal[["rv_light"]], colour = pal[["rv"]], linewidth = 0.65) +
  annotate("text", x = 0.50, y = 0.79, label = "CTRP9 knockout",
           family = "Arial", fontface = "bold", size = 3.1, colour = pal[["ink"]]) +
  annotate("text", x = 0.50, y = 0.69, label = "n=4 versus 3 wild type",
           family = "Arial", size = 2.40, colour = pal[["neutral"]]) +
  annotate("segment", x = 0.50, xend = 0.50, y = 0.61, yend = 0.47,
           linewidth = 1.2, colour = pal[["rv"]],
           arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  annotate("text", x = 0.50, y = 0.40, label = "-9.47",
           family = "Arial", fontface = "bold", size = 7.4, colour = pal[["rv"]]) +
  annotate("text", x = 0.50, y = 0.29, label = "C1qtnf9 log2 fold change",
           family = "Arial", size = 2.45, colour = pal[["ink"]]) +
  annotate("text", x = 0.50, y = 0.20,
           label = "raw P=3.54e-29\nFDR unavailable in source table",
           family = "Arial", size = 2.40, lineheight = 1.05, colour = pal[["neutral"]]) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(7, 7, 7, 7))

revision_fig1=TRUE
out="analysis/major_revision"
D="analysis/ecm_specificity"
r=read.delim(file.path(D,"animal.tsv"))
v=read.delim(file.path(D,"individual.tsv"))
stopifnot(all(names(v)[-1]==r$set))
labs6=rev(c("ECM organization","Collagen formation","ECM-receptor interaction","Focal adhesion","TGF-beta signaling","Matrisome"))
r$y=6:1
u=data.frame(y=rep(6:1,each=7)+c(.055,.185,.315,.445,-.08,-.245,-.41),value=as.vector(as.matrix(v[,-1])),group=rep(c(rep("CTRP9",4),rep("Luc",3)),6))
base6=list(scale_y_continuous(breaks=1:6,labels=labs6,limits=c(.45,6.8)),theme_minimal(base_size=8,base_family="Arial"),theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_line(colour="#E6ECEF"),axis.title.y=element_blank(),plot.title=element_text(size=8,face="bold"),axis.text=element_text(size=7,colour="#242A2E"),legend.position="none"))
p3=ggplot(u,aes(value,y))+base6+geom_point(aes(colour=group,shape=group),size=1.48)+scale_colour_manual(values=c(CTRP9="#1677A8",Luc="#D55E00"))+labs(title="Hearts: circles, CTRP9; triangles, Luc",x="Mean gene z score")
p4=ggplot(r,aes(diff,y))+base6+geom_vline(xintercept=0,colour="grey55",linetype=2)+geom_segment(aes(x=lo,xend=hi,yend=y),colour="#166958",linewidth=.55)+geom_point(colour="#166958",size=1.8)+geom_text(aes(x=.53,label=sprintf("%.3f",exactBH)),size=2.5)+annotate("text",x=.53,y=6.58,label="BH P",size=2.5,fontface=2)+scale_x_continuous(limits=c(-1.35,.75),breaks=c(-1,-.5,0))+theme(axis.text.y=element_blank())+labs(title="CTRP9 minus Luc",x="Mean difference (95% CI)")
p6=wrap_plots(p_gain,p_loss,p3,p4,ncol=2,widths=c(1.35,1),heights=c(1,1.12))+plot_annotation(tag_levels="a") & theme(plot.tag=element_text(size=9,face="bold",family="Arial"))
save_bundle(p6,file.path(out,"Fig6_ECM"),183,166)
ragg::agg_png(file.path(D,"preview.png"),width=183/25.4,height=166/25.4,units="in",res=125)
print(p6);dev.off()
