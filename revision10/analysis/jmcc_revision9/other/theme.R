suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(svglite)
  library(ragg)
  library(png)
  library(grid)
})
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
revision_fig1=TRUE
out="analysis/jmcc_revision9/other"
render_plot=function(plot,stem,ht,width=180){
  ragg::agg_png(file.path(out,paste0(stem,"_preview.png")),width=width,height=ht,units="mm",res=160,background="white")
  print(plot);dev.off()
  pix=png::readPNG(file.path(out,paste0(stem,"_preview.png")))
  png::writePNG(.2126*pix[,,1]+.7152*pix[,,2]+.0722*pix[,,3],file.path(out,paste0(stem,"_grey.png")))
  if ("export"%in%commandArgs(TRUE)) save_bundle(plot,file.path(out,stem),width,ht,600)
}
