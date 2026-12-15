#!/usr/bin/env Rscript

# R manuscript Figure 1 and historical Figure 6 candidate.
# Pass the root and --revision-fig1 to render only the current Figure 1.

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
# Figure 1. Study design and cross-cohort interpretation.
# Comparisons draw on the quantitative results in Figures 2 through 6.
# ---------------------------------------------------------------------------
cards <- data.frame(
  x = c(1.75, 5.00, 8.25),
  header = c("Rat RV pressure overload", "Human ventricular ECM", "Mouse CTRP9 perturbation"),
  cohort = c("MCT and PAB models",
             "TOF and end-stage LV failure",
             "Whole hearts from high-fat-fed mice"),
  finding = c(
    "RV C1qtnf9 was lower after MCT.\nThe PAB estimate was imprecise.\n\nNo marker correlation passed BH\ncorrection after group adjustment.",
    "Children with TOF had a higher\nRV matrix score than adult donors.\n\nC1QTNF9 correlated with the\n788-gene score across the LV cohort.",
    "Three collagen transcripts were\nlower after CTRP9 overexpression.\n\nNone rose significantly after\nC1qtnf9 deletion."
  ),
  fill = c(pal[["rv_light"]], pal[["ecm_light"]], pal[["perturb_light"]]),
  line = c(pal[["rv"]], pal[["ecm"]], pal[["perturb"]]),
  title_ink = c("#0F5D83", "#00664A", "#944100")
)

p1 <- ggplot() +
  annotate("text", x = 5, y = 9.65, label = "Study design and principal findings",
           family = "Arial", fontface = "bold", size = 4.1, colour = pal[["ink"]]) +
  annotate("text", x = 5, y = 9.15,
           label = "Public data from 10 GEO series and GTEx v8",
           family = "Arial", size = 2.55, colour = pal[["conclusion"]]) +
  geom_rect(data = cards, aes(xmin = x - 1.43, xmax = x + 1.43,
                              ymin = 4.35, ymax = 8.70, fill = fill, colour = line),
            linewidth = 0.55, show.legend = FALSE) +
  scale_fill_identity() + scale_colour_identity() +
  geom_text(data = cards, aes(x = x, y = 8.15, label = header, colour = title_ink),
            family = "Arial", fontface = "bold", size = 3.0, show.legend = FALSE) +
  geom_text(data = cards, aes(x = x, y = 7.62, label = cohort),
            family = "Arial", size = 2.40, colour = pal[["conclusion"]]) +
  geom_segment(data = cards, aes(x = x - 0.95, xend = x + 0.95, y = 7.22, yend = 7.22),
               linewidth = 0.30, colour = "white") +
  geom_text(data = cards, aes(x = x, y = 5.80, label = finding),
            family = "Arial", size = 2.40, lineheight = 1.12, colour = pal[["ink"]]) +
  annotate("rect", xmin = 1.05, xmax = 8.95, ymin = 1.35, ymax = 3.86,
           fill = pal[["conclusion_light"]], colour = pal[["conclusion"]], linewidth = 0.6) +
  annotate("text", x = 5, y = 3.32,
           label = "The two human ECM-enriched modules shared 11 genes",
           family = "Arial", fontface = "bold", size = 3.0, colour = pal[["conclusion"]]) +
  annotate("segment", x = 1.95, xend = 8.05, y = 2.96, yend = 2.96,
           linewidth = 0.35, colour = "white") +
  annotate("text", x = 5, y = 2.22,
           label = "After adjustment for diagnosis, C1QTNF9 expression correlated weakly\nwith the shared 11-gene score in both ventricular cohorts.",
           family = "Arial", fontface = "bold", size = 3.15, lineheight = 1.10,
           colour = pal[["ink"]]) +
  annotate("text", x = 5, y = 0.63,
           label = "RV, right ventricle. LV, left ventricle. ECM, extracellular matrix. BH, Benjamini–Hochberg.\nMCT, monocrotaline. PAB, pulmonary artery banding. TOF, tetralogy of Fallot.",
           family = "Arial", size = 2.40, colour = pal[["ink"]]) +
  coord_cartesian(xlim = c(0.10, 9.90), ylim = c(0.30, 10.0), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(8, 8, 8, 8))

fig1_stem <- if (revision_fig1) "Fig1_study_design" else "Fig1_evidence_architecture_candidate"
save_bundle(p1, file.path(out, fig1_stem), 183, 105)
if (revision_fig1) quit(save = "no", status = 0L)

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
  "CTRP9 gain lowers collagen transcripts",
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

p6 <- (p_gain | p_loss) +
  plot_layout(widths = c(1.65, 0.75), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"))

save_bundle(p6, file.path(out, "Fig6_perturbation_lollipop_candidate"), 183, 82)

writeLines(c(
  "Figure 1 core conclusion: complementary public cohorts support a context-dependent relationship between C1QTNF9/CTRP9 and ECM remodeling.",
  "Figure 6 core conclusion: CTRP9 gain accompanies lower collagen transcripts, while the knockout table primarily confirms target depletion.",
  "Inputs:",
  "  data/processed/GSE219101_AAV_CTRP9.tsv",
  "  data/processed/GSE219101_WT_vs_KO.tsv",
  "Outputs are candidates and do not overwrite submission figures."
), file.path(out, "CANDIDATE_CONTRACT.txt"))

