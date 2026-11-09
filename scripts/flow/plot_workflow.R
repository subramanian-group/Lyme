# Supplementary Figure 3a. Gate definitions follow the representative
# revised sequence supplied by Clifford Rostomily on 2026-11-04. Monocyte
# Dump markers (CD3/CD19) are confirmed by the original gating script and
# the monocyte-panel antibody record; see fig_s3_files/PROVENANCE.md.
# Render a code-based schematic; no event-level data or thresholds are refitted.
plot_flow_workflow <- function() {
  grid::grid.newpage()
  grid::grid.text("Flow cytometry workflow", x = 0.5, y = 0.965,
                  gp = grid::gpar(fontfamily = "Arial", fontsize = 17, fontface = "bold"))
  card <- function(y, height, title, body, fill = "#F1F5F9") {
    grid::grid.roundrect(x = 0.5, y = y, width = 0.9, height = height,
                        r = grid::unit(3, "mm"),
                        gp = grid::gpar(fill = fill, col = "#94A3B8", lwd = 0.8))
    grid::grid.text(title, x = 0.075, y = y + height/2 - 0.021,
                    just = c("left", "top"),
                    gp = grid::gpar(fontfamily = "Arial", fontsize = 11, fontface = "bold", col = "#0F172A"))
    grid::grid.text(body, x = 0.075, y = y + height/2 - 0.052,
                    just = c("left", "top"),
                    gp = grid::gpar(fontfamily = "Arial", fontsize = 10, lineheight = 1.3, col = "#1E293B"))
  }
  arrow <- function(top, bottom) {
    grid::grid.lines(x = c(0.5,0.5), y = c(top,bottom),
                     arrow = grid::arrow(length = grid::unit(2.5,"mm"), type = "closed"),
                     gp = grid::gpar(col = "#475569", lwd = 1.2))
  }
  card(0.885, 0.09, "1  Acquisition",
       "Four panels: monocyte, DC/NK, B cell and T cell\nSix experiments; BD LSR II flow cytometer")
  arrow(0.837, 0.812)
  card(0.735, 0.15, "2  Preprocessing",
       paste("Remove artifacts and samples with <30,000 events; exclude debris and doublets (3 SD)",
             "Compensate fluorescence; apply panel-specific asinh transformations",
             "Remove unstable periods with flowClean; exclude dead cells", sep = "\n"))
  arrow(0.657, 0.632)
  card(0.53, 0.20, "3  Parent gates after live-cell selection",
       paste("Monocytes: CD3\u2212CD19\u2212 (Dump\u2212) \u2192 HLA-DR+ \u2192 CD14+ or CD16+",
             "DC/NK: Dump\u2212 (CD3\u2212 CD19\u2212 CD14\u2212)",
             "B cells: CD19+",
             "T cells: CD3+",
             "Thresholds were reviewed and corrected manually; see panel b.", sep = "\n"),
       fill = "#E8F3F1")
  arrow(0.427, 0.402)
  card(0.36, 0.08, "4  Peak alignment", "gaussNorm peak alignment")
  arrow(0.317, 0.292)
  card(0.225, 0.13, "5  Clustering and annotation",
       paste("Monocyte, DC/NK and B-cell panels:",
             "FlowSOM \u2192 ConsensusClusterPlus \u2192 manual merging and annotation",
             "T-cell panel: flowDensity clustering \u2192 manual annotation", sep = "\n"))
  arrow(0.157, 0.132)
  card(0.085, 0.09, "6  Downstream analysis",
       "Population proportions; differential abundance; integration with Olink")
}
