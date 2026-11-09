# Re-export the Figure 6c/d plot objects saved by the most recent fig_6.qmd run.
# This is for typography/export changes only. Rerender fig_6.qmd after data or
# statistical code changes; this script deliberately does not refit models.
suppressPackageStartupMessages({
  library(ggplot2)
  library(ragg)
  library(here)
})
update_geom_defaults("text", list(family = "Arial"))

panels <- commandArgs(trailingOnly = TRUE)
if (!length(panels)) panels <- c("c", "d")
stopifnot(all(panels %in% c("c", "d")))
for (panel in panels) {
  cache <- here::here("data", "intermediate", "03_public_skin_rna",
                      paste0("figure6", panel, "_plot.rds"))
  if (!file.exists(cache)) stop("Render fig_6.qmd first; missing plot cache: ", cache)
  filename <- if (panel == "c") {
    "figure_06c_skin_scrnaseq_marker_heatmap.png"
  } else {
    "figure_06d_skin_kegg_enzyme_heatmap.png"
  }
  plot <- readRDS(cache) + theme(axis.text.x = element_text(margin = margin(t = 8)))
  ggsave(here::here("fig_6_files", filename), plot,
         device = ragg::agg_png, dpi = 600, units = "in",
         width = if (panel == "c") 4 else 6, height = 13 / 3,
         bg = "white")
}
